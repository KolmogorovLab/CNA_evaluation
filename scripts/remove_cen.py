#!/usr/bin/env python3

import sys

hets_file, cen_file = sys.argv[1], sys.argv[2]

cen_coords = {}
for line in open(cen_file, "r"):
    if line.startswith("#"):
        continue
    fields = line.strip().split()
    cen_coords[fields[0]] = (int(fields[1]), int(fields[2]))

for line in open(hets_file, "r"):
    line = line.strip()
    fields = line.split()

    cen = cen_coords[fields[0]]
    if int(fields[1]) < cen[0] or int(fields[1]) > cen[1]:
        print(line)
