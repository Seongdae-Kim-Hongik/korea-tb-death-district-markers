#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import csv, os, sys, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
RAW = os.environ["ST_TBD_RAW"]
OUT = os.environ["ST_TBD_SOURCE"]
os.makedirs(os.path.dirname(OUT), exist_ok=True)
n = 0
with open(RAW, newline="", encoding="utf-8-sig") as fi, open(OUT, "w", newline="", encoding="utf-8") as fo:
    r = csv.reader(fi); h = next(r); w = csv.writer(fo); w.writerow(h); k = h.index("C1_NM")
    for row in r:
        if row[k] == "\ud638\ud761\uae30 \uacb0\ud575 (A15-A16)": w.writerow(row); n += 1
print("rows", n, "sha256", hashlib.sha256(open(OUT, "rb").read()).hexdigest())
