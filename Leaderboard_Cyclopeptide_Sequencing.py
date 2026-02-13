aa_masses = [
    57, 71, 87, 97, 99, 101, 103, 113, 114,
    115, 128, 129, 131, 137, 147, 156, 163, 186
]

def peptide_mass(peptide):
    return sum(peptide)


# Efficient cyclic spectrum using prefix mass
def cyclic_spectrum(peptide):
    spectrum = [0]
    prefix = [0]

    for mass in peptide:
        prefix.append(prefix[-1] + mass)

    total_mass = prefix[-1]
    n = len(peptide)

    for i in range(n):
        for j in range(i + 1, n + 1):
            sub_mass = prefix[j] - prefix[i]
            spectrum.append(sub_mass)
            if i > 0 and j < n:
                spectrum.append(total_mass - sub_mass)

    return sorted(spectrum)


def linear_spectrum(peptide):
    spectrum = [0]
    prefix = [0]

    for mass in peptide:
        prefix.append(prefix[-1] + mass)

    n = len(peptide)

    for i in range(n):
        for j in range(i + 1, n + 1):
            spectrum.append(prefix[j] - prefix[i])

    return sorted(spectrum)


def score(peptide, spectrum, cyclic=True):
    theo = cyclic_spectrum(peptide) if cyclic else linear_spectrum(peptide)
    spec_copy = spectrum[:]
    count = 0

    for mass in theo:
        if mass in spec_copy:
            count += 1
            spec_copy.remove(mass)

    return count


def trim(leaderboard, spectrum, N):
    scored = [(pep, score(pep, spectrum, cyclic=False)) for pep in leaderboard]
    scored.sort(key=lambda x: x[1], reverse=True)

    if len(scored) <= N:
        return [p for p, _ in scored]

    cutoff = scored[N - 1][1]
    return [p for p, s in scored if s >= cutoff]


def leaderboard_cyclopeptide_sequencing(spectrum, N):
    leaderboard = [[]]
    leader_peptide = []
    parent_mass = max(spectrum)

    while leaderboard:
        # Expand
        leaderboard = [
            peptide + [mass]
            for peptide in leaderboard
            for mass in aa_masses
        ]

        new_leaderboard = []

        for peptide in leaderboard:
            mass = peptide_mass(peptide)

            if mass == parent_mass:
                if score(peptide, spectrum) > score(leader_peptide, spectrum):
                    leader_peptide = peptide

            if mass <= parent_mass:
                new_leaderboard.append(peptide)

        leaderboard = trim(new_leaderboard, spectrum, N)

    return leader_peptide


# Test case
spectrum = [0, 97, 113, 128, 210, 225, 241, 338]
N = 10

result = leaderboard_cyclopeptide_sequencing(spectrum, N)
print("-".join(map(str, result)))
