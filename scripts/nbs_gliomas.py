import csv
import time
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.stats import t as tdist
# FDR Benjamini-Hochberg implementado con NumPy
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

BASE = Path("ds001226")
OUT = Path("resultados/NBS")
OUT.mkdir(parents=True, exist_ok=True)

N_PERM = 5000
SEED = 2026
THRESHOLDS = [2.5, 3.0, 3.5]

controls = [f"CON{i:02d}" for i in range(1, 12)]
patients = [
    "PAT05", "PAT16", "PAT20", "PAT22", "PAT25",
    "PAT26", "PAT27", "PAT28", "PAT29", "PAT31"
]
subjects = controls + patients

# Leer metadatos
with (BASE / "participants.tsv").open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    reader.fieldnames = [x.strip() for x in reader.fieldnames]
    metadata = {
        r["participant_id"].strip().replace("sub-", ""): r
        for r in reader
    }

ages, trs, matrices = [], [], []
i, j = np.triu_indices(68, k=1)

for subject in subjects:
    row = metadata[subject]
    ages.append(float(row["age"].strip()))
    trs.append(float(row["fmri TR"].strip()) / 1000)

    path = (BASE / "derivatives/TVB" /
            f"sub-{subject}/ses-preop/FC.mat")
    mat = np.asarray(loadmat(path)["FC_cc_DK68"], dtype=float)

    if mat.shape != (68, 68):
        raise ValueError(f"Dimensiones incorrectas: {subject}")
    if not np.isfinite(mat).all():
        raise ValueError(f"Valores no finitos: {subject}")
    if not np.allclose(mat, mat.T, atol=1e-6):
        raise ValueError(f"Matriz asimetrica: {subject}")
    if np.any(np.abs(mat[i, j]) > 1.000001):
        raise ValueError(f"Correlaciones fuera de rango: {subject}")

    # Fisher z, solo conexiones fuera de diagonal
    matrices.append(np.arctanh(np.clip(mat[i, j], -0.999999, 0.999999)))

Y = np.vstack(matrices)
group = np.array([0]*len(controls) + [1]*len(patients))
age = np.asarray(ages)
tr = np.asarray(trs)

# Modelo completo: intercepto, grupo, edad, TR
X = np.column_stack([
    np.ones(len(subjects)),
    group,
    age - age.mean(),
    tr - tr.mean()
])

# Modelo reducido: intercepto, edad, TR
Z = X[:, [0, 2, 3]]

n, p = X.shape
df = n - np.linalg.matrix_rank(X)

if np.linalg.matrix_rank(X) != p:
    raise ValueError("Modelo de diseño sin rango completo")

XtX_inv = np.linalg.inv(X.T @ X)
pinv_X = np.linalg.pinv(X)
pinv_Z = np.linalg.pinv(Z)

# Estadistico t del coeficiente de grupo
def group_t(data):
    beta = pinv_X @ data
    residual = data - X @ beta
    mse = np.sum(residual**2, axis=0) / df
    se = np.sqrt(mse * XtX_inv[1, 1])
    return np.divide(
        beta[1], se,
        out=np.zeros_like(beta[1]),
        where=se > 0
    )

# Tamaños de componentes: numero de conexiones
def components(tvals, threshold, direction):
    selected = np.where(direction * tvals > threshold)[0]
    if len(selected) == 0:
        return []

    a, b = i[selected], j[selected]
    graph = coo_matrix(
        (np.ones(2*len(selected)),
         (np.r_[a,b], np.r_[b,a])),
        shape=(68,68)
    ).tocsr()

    _, labels = connected_components(graph, directed=False)
    result = []

    for label in np.unique(labels[a]):
        edges = selected[labels[a] == label]
        result.append(edges)

    return sorted(result, key=len, reverse=True)

t_obs = group_t(Y)

# Freedman-Lane: ajustar modelo reducido,
# permutar residuos y reconstruir respuesta
fitted = Z @ (pinv_Z @ Y)
residuals = Y - fitted
rng = np.random.default_rng(SEED)

null_max = {
    (direction, threshold): np.zeros(N_PERM, dtype=int)
    for direction in [-1, 1]
    for threshold in THRESHOLDS
}

print(f"Sujetos: {n}; conexiones: {Y.shape[1]}; GL: {df}",
      flush=True)
print(f"Permutaciones: {N_PERM}", flush=True)

start = time.time()

for perm in range(N_PERM):
    order = rng.permutation(n)
    simulated = fitted + residuals[order, :]
    t_perm = group_t(simulated)

    for direction in [-1, 1]:
        for threshold in THRESHOLDS:
            comps = components(t_perm, threshold, direction)
            null_max[(direction, threshold)][perm] = (
                len(comps[0]) if comps else 0
            )

    if (perm + 1) % 500 == 0:
        print(f"{perm+1}/{N_PERM} permutaciones",
              flush=True)

rows = []

for direction, name in [
    (-1, "Controles > Gliomas"),
    (1, "Gliomas > Controles")
]:
    for threshold in THRESHOLDS:
        comps = components(t_obs, threshold, direction)
        null = null_max[(direction, threshold)]

        if not comps:
            rows.append([name, threshold, 0, 0, 1.0])
            continue

        for number, edges in enumerate(comps, 1):
            nodes = np.unique(np.r_[i[edges], j[edges]])
            extent = len(edges)
            p_fwe = (1 + np.count_nonzero(null >= extent)) / (N_PERM + 1)

            rows.append([
                name, threshold, extent, len(nodes), p_fwe
            ])

            if number == 1:
                filename = (
                    f"aristas_{'gliomas' if direction == 1 else 'controles'}"
                    f"_t{threshold}.csv"
                )
                with (OUT / filename).open("w", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow(["ROI_i", "ROI_j", "t_grupo"])
                    for edge in edges:
                        writer.writerow([
                            int(i[edge]+1),
                            int(j[edge]+1),
                            float(t_obs[edge])
                        ])

with (OUT / "resumen_nbs.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow([
        "contraste", "umbral_t", "conexiones",
        "nodos", "p_FWE"
    ])
    writer.writerows(rows)

# Comparaciones individuales: exploratorias
p_two = 2 * tdist.sf(np.abs(t_obs), df)
p_bonf = np.minimum(p_two * len(p_two), 1)
orden = np.argsort(p_two)
p_ordenados = p_two[orden]
m = len(p_two)
q_ordenados = np.minimum.accumulate(
    (p_ordenados * m / np.arange(1, m + 1))[::-1]
)[::-1]
p_fdr = np.empty(m)
p_fdr[orden] = np.clip(q_ordenados, 0, 1)

with (OUT / "parametros.txt").open("w") as f:
    f.write(f"Sujetos: {n}\n")
    f.write(f"Controles: {len(controls)}\n")
    f.write(f"Gliomas: {len(patients)}\n")
    f.write(f"Conexiones: {Y.shape[1]}\n")
    f.write(f"Grados de libertad: {df}\n")
    f.write(f"Permutaciones: {N_PERM}\n")
    f.write(f"Semilla: {SEED}\n")
    f.write("Modelo: grupo + edad + TR\n")
    f.write("NBS: extension, Freedman-Lane\n")
    f.write(f"Bonferroni p<0.05: {np.sum(p_bonf < 0.05)}\n")
    f.write(f"FDR BH q<0.05: {np.sum(p_fdr < 0.05)}\n")

np.save(OUT / "t_observado.npy", t_obs)

print("\n=== RESULTADOS NBS ===")
for row in rows:
    print(row)

print(f"\nTiempo: {(time.time()-start)/60:.1f} minutos")
print(f"Resultados guardados en: {OUT}")
