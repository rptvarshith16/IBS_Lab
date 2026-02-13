
aa_mass = {
    'G': 57, 'A': 71, 'S': 87, 'P': 97, 'V': 99,
    'T': 101, 'C': 103, 'I': 113, 'L': 113,
    'N': 114, 'D': 115, 'K': 128, 'Q': 128,
    'E': 129, 'M': 131, 'H': 137, 'F': 147,
    'R': 156, 'Y': 163, 'W': 186
}

sequence = (
    "PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTL"
)

def peptide_mass(peptide):
    return sum(aa_mass[aa] for aa in peptide)

def cyclic_spectrum(peptide):
    spectrum = [0]
    n = len(peptide)
    doubled = peptide + peptide

    for length in range(1, n):
        for start in range(n):
            subpep = doubled[start:start + length]
            spectrum.append(peptide_mass(subpep))

    spectrum.append(peptide_mass(peptide))
    return sorted(spectrum)

given_spectrum = [0, 97, 113, 128, 210, 225, 241, 338]
ParentMass = max(given_spectrum)

matching_peptides = []

for i in range(len(sequence)):
    for j in range(i + 1, len(sequence) + 1):
        peptide = sequence[i:j]

        if peptide_mass(peptide) == ParentMass:
            spec = cyclic_spectrum(peptide)

            # Check if given spectrum is a subset of generated spectrum
            if all(m in spec for m in given_spectrum):
                matching_peptides.append(peptide)

print("Matching Peptides:")
for p in matching_peptides:
    print(p)
