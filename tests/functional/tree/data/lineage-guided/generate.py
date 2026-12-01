"""
Generate the synthetic data of the lineage-guided tree tests: founders evolving along
the guide tree and a few sequences per lineage, written as an alignment with the
founders, the founders alone, metadata with lineages and dates, and the guide tree.

Each lineage has two defining mutations at sites of its own (the first ten sites),
which its sublineages inherit. Each sequence has one or two private mutations at the
remaining sites, different from those of the other sequences of its lineage, so that no
two sequences are identical.

Run from this directory: python3 generate.py
"""
import random

GUIDE_NEWICK = "(((A.1.1)A.1,A.2)A,B)unassigned;"
LENGTH = 28
# lineage: (parent, sites of its defining mutations)
LINEAGES = {
    'A': (None, [0, 1]),
    'B': (None, [2, 3]),
    'A.1': ('A', [4, 5]),
    'A.2': ('A', [6, 7]),
    'A.1.1': ('A.1', [8, 9]),
}
PRIVATE_SITES = range(10, LENGTH)


def mutate(seq, sites, rng):
    seq = list(seq)
    for site in sites:
        seq[site] = rng.choice([b for b in 'ACGT' if b != seq[site]])
    return ''.join(seq)


rng = random.Random(1)
root = ''.join(rng.choice('ACGT') for _ in range(LENGTH))
founders = {}
for lineage, (parent, sites) in LINEAGES.items():
    founders[lineage] = mutate(founders[parent] if parent else root, sites, rng)

sequences, metadata = {}, []
year = 2000
for lineage, founder in founders.items():
    first_sites = rng.sample(PRIVATE_SITES, 4)
    for i, first_site in enumerate(first_sites):
        name = f"{lineage}/seq{i}"
        sites = [first_site] + rng.sample([s for s in PRIVATE_SITES if s != first_site], rng.randint(0, 1))
        sequences[name] = mutate(founder, sites, rng)
        metadata.append((name, f"{year + i}-01-15", lineage))
    year += 5
# an old sequence without a lineage call, at the root of the nomenclature
sequences['old/1968'] = mutate(root, rng.sample(PRIVATE_SITES, 1), rng)
metadata.append(('old/1968', '1968-06-01', ''))


def write_fasta(path, records):
    with open(path, 'w') as f:
        f.writelines(f">{name}\n{seq}\n" for name, seq in records.items())


write_fasta('sequences.fasta', sequences)
write_fasta('founders.fasta', founders)
write_fasta('aligned.fasta', {**sequences, **founders})
with open('metadata.tsv', 'w') as f:
    f.write('strain\tdate\tclade\n')
    f.writelines(f"{name}\t{date}\t{lineage}\n" for name, date, lineage in metadata)
with open('guide.nwk', 'w') as f:
    f.write(GUIDE_NEWICK + '\n')
