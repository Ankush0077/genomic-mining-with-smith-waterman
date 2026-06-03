def smith_waterman(query_gene, genome):
    # --- SCORING RULES ---
    MATCH = 2
    MISMATCH = -1
    GAP = -1
    
    n, m = len(query_gene), len(genome)
    
    # --- STEP 1: INITIALIZATION (Zeros) ---
    grid = [[0 for _ in range(m + 1)] for _ in range(n + 1)]
    
    max_score = 0
    max_pos = (0, 0)
        
    # --- STEP 2: MATRIX FILLING (Floor of Zero) ---
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if query_gene[i-1] == genome[j-1]:
                diag = grid[i-1][j-1] + MATCH
            else:
                diag = grid[i-1][j-1] + MISMATCH
                
            left = grid[i][j-1] + GAP
            top  = grid[i-1][j] + GAP
            
            # The Smith-Waterman "Floor of Zero" rule
            grid[i][j] = max(0, diag, left, top)
            
            # Track the absolute highest score in the matrix
            if grid[i][j] > max_score:
                max_score = grid[i][j]
                max_pos = (i, j)
                
    # --- STEP 3: TRACEBACK (Peak to Zero) ---
    align_gene, align_genome = "", ""
    i, j = max_pos
    end_index = j  # Where the gene ends in the genome
    
    # Traceback stops when it hits a 0
    while grid[i][j] != 0:
        if i > 0 and j > 0 and grid[i][j] == grid[i-1][j-1] + (MATCH if query_gene[i-1] == genome[j-1] else MISMATCH):
            align_gene += query_gene[i-1]
            align_genome += genome[j-1]
            i -= 1; j -= 1
        elif i > 0 and grid[i][j] == grid[i-1][j] + GAP:
            align_gene += query_gene[i-1]
            align_genome += "-"
            i -= 1
        else:
            align_gene += "-"
            align_genome += genome[j-1]
            j -= 1
            
    start_index = j + 1  # Where the gene begins in the genome
            
    return max_score, align_gene[::-1], align_genome[::-1], start_index, end_index

# --- MAIN EXECUTION ---
# 36 bp SARS-CoV-2 Spike Snippet
spike_gene = "ATGTTCGTCTTCCTGGTCCTGCTCAGTCTCGTTCAG" 

# 237 bp Bat Coronavirus Genome Snippet
bat_genome = (
    "GCTAGCTAGCTACGATCGATCGATCGATCGTAGCTAGCTAGCTAGCTACGATCGATCGATCGTAGCTA"
    "GCTAGCTACGATCGATCGATCGTAGCTAGCTAGATGTTCGTCTTCCTAGTCCTGCTCAGCCTCGTTCA"
    "GCGATCGATCGATCGTAGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGCTACGATCGATCGA"
    "TCGTAGCTAGCTAGCTACGATCGATCGATCGTA"
)

print("==================================================")
print(" VIRALSLEUTH: Smith-Waterman Genomic Search")
print("==================================================\n")

score, a_gene, a_genome, start, end = smith_waterman(spike_gene, bat_genome)

print(f"Max Local Alignment Score: {score}")
print(f"Spike Gene located in Bat Genome at index [{start} to {end}]\n")
print(f"SARS-CoV-2 Spike: {a_gene}")
print(f"Bat CoV Genome:   {a_genome}")
print("\n==================================================")
