# Genomic Mining with Smith-Waterman

This repository contains a Python implementation of the **Smith-Waterman algorithm** built from scratch. It is designed to perform **local sequence alignment**, locating small genetic sequences hidden inside massive genomes.

## 🎯 Objective
To simulate a real-world bioinformatics search by locating a 36-base-pair snippet of the **SARS-CoV-2 Spike Protein gene** hidden inside a much larger 237-base-pair simulated **Bat Coronavirus genome**. Using the "Floor of Zero" dynamic programming rule, the algorithm must ignore the non-matching genomic boundaries and extract only the target gene.

## ⚙️ How it Works
Unlike global alignment, this algorithm features:
1. **Zero Initialization:** The grid boundaries start at 0, preventing gap penalties for unmatching genomic edges.
2. **The Floor of Zero:** Any negative alignment calculation is reset to 0, stopping bad alignments and restarting the search.
3. **Peak Traceback:** The traceback begins at the absolute highest score in the matrix and stops upon hitting a 0.

## 🧬 Conclusion
The script successfully bypasses 200+ base pairs of "garbage" sequence and isolates the Spike gene between index `102` and `137` of the bat genome. It yields a peak local alignment score of 66 and visually highlights two point mutations (G→A and T→C), showcasing exactly how epidemiologists track viral evolution and zoonotic spillovers computationally.
