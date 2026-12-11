#!/usr/bin/env python3

"""
Getting number SVs per chromosome
"""

import os
import sys
from collections import defaultdict


sv_by_chr = defaultdict(int)
for line in sys.stdin:
    if line.startswith("#"):
        continue

    sv_by_chr[line.split()[0]] += 1

for c in sorted(sv_by_chr, key=sv_by_chr.get, reverse=True):
    print(c, sv_by_chr[c])
