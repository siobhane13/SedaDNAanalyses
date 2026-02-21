# Load species taxIDs
with open("species_taxids.txt") as f:
    species_ids = set(line.strip() for line in f)

# Load parent relationships from nodes.dmp
parent = {}
with open("nodes.dmp") as f:
    for line in f:
        parts = line.split("|")
        taxid = parts[0].strip()
        parent_id = parts[1].strip()
        parent[taxid] = parent_id

MAMMALIA = "40674"

def is_descendant_of_mammalia(taxid):
    while taxid in parent:
        if taxid == MAMMALIA:
            return True
        if taxid == parent[taxid]:  # reached root
            return False
        taxid = parent[taxid]
    return False

mammalia_ids = [tid for tid in species_ids if is_descendant_of_mammalia(tid)]

with open("mammalia_taxids.txt", "w") as out:
    for tid in sorted(mammalia_ids):
        out.write(tid + "\n")
