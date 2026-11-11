from pathlib import Path
from chimerax.core.commands import run

origem = Path(r"C:\Users\Dri\boltz-denoising-analysis\dssp\data\frames_cif_tensor")
destino = Path(r"C:\Users\Dri\boltz-native-contacts-12lo\data\trajectory")

# O frame 000 já foi convertido e validado.
for i in range(1, 200):
    cif = origem / f"frame_{i:03d}.cif"
    pdb = destino / f"frame_{i:03d}.pdb"

    run(session, f'open "{cif.as_posix()}"')
    run(session, f'save "{pdb.as_posix()}" format pdb')
    run(session, "close")

    print(f"Convertido: frame_{i:03d}.pdb")

print("Conversão concluída!")
