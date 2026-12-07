
import mdtraj as md

# Caminhos dos arquivos
arquivo_referencia = "data/reference/12LO.pdb"
arquivo_trajetoria = "data/trajectory/frame_000.pdb"

# Carregar estruturas
referencia = md.load(arquivo_referencia)
trajetoria = md.load(arquivo_trajetoria)


def resumir_estrutura(nome, estrutura):
    print(f"\n===== {nome} =====")

    topologia = estrutura.topology

    print(f"Total de atomos: {topologia.n_atoms}")
    print(f"Total de residuos: {topologia.n_residues}")
    print(f"Total de cadeias: {topologia.n_chains}")

    for cadeia in topologia.chains:
        atomos = list(cadeia.atoms)
        residuos = list(cadeia.residues)

        print(f"\nCadeia {cadeia.index}:")
        print(f"  Atomos: {len(atomos)}")
        print(f"  Residuos: {len(residuos)}")

        if atomos:
            print("  Primeiro atomo:", atomos[0])
            print("  Ultimo atomo:", atomos[-1])

        oxt = [
            atomo for atomo in atomos
            if atomo.name == "OXT"
        ]

        print(f"  Atomos OXT: {len(oxt)}")
        for atomo in oxt:
            print("   ", atomo)


resumir_estrutura("REFERENCIA", referencia)
resumir_estrutura("TRAJETORIA", trajetoria)

# COMPARAÇÃO DOS ÁTOMOS
def identidade_atomo(atomo):
    return (
        atomo.residue.resSeq,
        atomo.residue.name,
        atomo.name
    )


# Selecionar os átomos da cadeia proteica da referência,
# excluindo o OXT da GLU56
atomos_referencia = [
    atomo
    for atomo in referencia.topology.atoms
    if atomo.residue.chain.index == 0
    and atomo.name != "OXT"
]

# Selecionar todos os átomos da trajetória
atomos_trajetoria = list(trajetoria.topology.atoms)


# Criar listas com a identidade de cada átomo
identidades_referencia = [
    identidade_atomo(atomo)
    for atomo in atomos_referencia
]

identidades_trajetoria = [
    identidade_atomo(atomo)
    for atomo in atomos_trajetoria
]


# Comparar as listas
print("\n===== COMPARAÇÃO DOS ÁTOMOS =====")

print("Átomos na referência:", len(identidades_referencia))
print("Átomos na trajetória:", len(identidades_trajetoria))

if identidades_referencia == identidades_trajetoria:
    print("\nRESULTADO: As estruturas possuem os mesmos átomos,")
    print("na mesma ordem.")
else:
    print("\nRESULTADO: Foram encontradas diferenças.")

    for i, (ref, traj) in enumerate(
        zip(identidades_referencia, identidades_trajetoria)
    ):
        if ref != traj:
            print(f"\nPrimeira diferença na posição {i}:")
            print("Referência:", ref)
            print("Trajetória:", traj)
            break

    if len(identidades_referencia) != len(identidades_trajetoria):
        print("\nAs listas também possuem tamanhos diferentes.")


from pathlib import Path

# VALIDAÇÃO DOS 200 FRAMES
pasta_trajectory = Path("data/trajectory")

arquivos_frames = sorted(
    pasta_trajectory.glob("frame_*.pdb")
)

print("\n===== VALIDAÇÃO DA TRAJETÓRIA COMPLETA =====")
print("Frames encontrados:", len(arquivos_frames))

frames_validos = 0
frames_com_erro = []

for arquivo in arquivos_frames:

    frame = md.load(str(arquivo))

    atomos_frame = [
        identidade_atomo(atomo)
        for atomo in frame.topology.atoms
    ]

    if atomos_frame == identidades_referencia:
        frames_validos += 1
    else:
        frames_com_erro.append(arquivo.name)

print("Frames válidos:", frames_validos)
print("Frames com diferenças:", len(frames_com_erro))

if frames_com_erro:
    print("Arquivos com diferenças:")
    for nome in frames_com_erro:
        print(nome)
else:
    print("\nTodos os frames possuem os mesmos átomos")
    print("na mesma ordem da referência.")
