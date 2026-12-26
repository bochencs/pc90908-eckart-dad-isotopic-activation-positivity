"""Check a complete successful run of certified.cpp in any OpenMP scheduling order."""

from pathlib import Path
import re

lines = Path(__file__).with_name("certified.log").read_text().splitlines()
assert lines.pop() == "slabs [-146,18) failed 0"
indices = set()
total_visits = total_leaves = total_bins = 0
for line in lines:
    row = re.fullmatch(r"slab (-?\d+) visited (\d+) leaves (\d+) failed 0 bins (\d+)", line)
    assert row, line
    index, visits, leaves, bins = map(int, row.groups())
    assert index not in indices
    indices.add(index)
    assert leaves >= 6 and visits == 2 * leaves - 6
    total_visits += visits
    total_leaves += leaves
    total_bins += bins
assert indices == set(range(-146, 18))
print(f"{len(indices)} slabs, {total_visits} visits, {total_leaves} leaves, {total_bins} bins")
