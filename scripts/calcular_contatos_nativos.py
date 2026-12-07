
import mdtraj as md
import numpy as np

# Caminho da estrutura de referência
arquivo_referencia = "data/reference/12LO.pdb"

# Carregar a estrutura
referencia = md.load(arquivo_referencia)

# Selecionar os átomos da cadeia proteica
indices = referencia.topology.select("chainid 0 and not name OXT")

# Criar uma estrutura contendo apenas esses átomos
referencia = referencia.atom_slice(indices)

# Obter as coordenadas atômicas
coordenadas = referencia.xyz[0]

print("Número de atomos:", referencia.n_atoms)
print("Formato das coordenadas:", coordenadas.shape)
print("Primeiro atomo:", referencia.topology.atom(0))


from scipy.spatial.distance import cdist

# Calcular a matriz de distâncias
matriz_distancias = cdist(coordenadas, coordenadas)

print("\nFormato da matriz:", matriz_distancias.shape)
print("Distância do atomo 0 para ele mesmo:",
      matriz_distancias[0, 0])
print("Distancia entre os atomos 0 e 1:",
      matriz_distancias[0, 1])

# Obter os índices dos resíduos de cada átomo
indices_residuos = np.array([
    atom.residue.index
    for atom in referencia.topology.atoms
])

print("\nFormato dos indices dos residuos:", indices_residuos.shape)
print("Indices dos residuos dos primeiros 10 átomos:")
print(indices_residuos[:10])

# Identificar os contatos nativos
contatos_nativos = []

for i in range(referencia.n_atoms):
    for j in range(i + 1, referencia.n_atoms):

        distancia = matriz_distancias[i, j]

        residuo_i = indices_residuos[i]
        residuo_j = indices_residuos[j]

        separacao = abs(residuo_i - residuo_j)

        if distancia <= 0.35 and separacao > 3:
            contatos_nativos.append((i, j))

print("\nNúmero de contatos nativos:", len(contatos_nativos))

# Conferir os primeiros 10 contatos nativos
print("\nPrimeiros 10 contatos nativos:")

for i, j in contatos_nativos[:10]:
    print(
        f"Atomos {i} e {j} | "
        f"Residuos {indices_residuos[i]} e {indices_residuos[j]} | "
        f"Distancia: {matriz_distancias[i, j]:.4f} nm"
    )