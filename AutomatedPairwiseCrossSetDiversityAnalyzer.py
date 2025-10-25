
"""
Cross-Set and Intra-Set Sequence Diversity Analyzer
Created by Roi Dupart and Allyn Schoeffler
Loyola University New Orleans
2025
"""

from Bio import SeqIO
from Bio.Phylo.TreeConstruction import DistanceCalculator
from Bio.Align import MultipleSeqAlignment
from Bio import Align
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import sys

# A list of fasta format files containing unaligned sequences
files = ['LEPs_only.txt', 'ZEPs_have_LEPs.txt', 'ZEPs_no_LEPs.txt']

# this function computes the similarity of sequences within a set
def singleset(file):
    # Load sequences - BioPython does all the work
    records = list(SeqIO.parse(file, "fasta"))

    # create a pairwise aligner
    # You can select a more sophisticated protein alignment scoring matrix 
    # or a simple identity matrix. Comment one of these out to de-select.

    ## protein alignment scoring matrix
    #aligner = Align.PairwiseAligner(scoring = 'blastp')

    ## identity matrix
    aligner = Align.PairwiseAligner(match_score = 1.0)

    # align and harvest scores using Protein BLAST defaults
    ## determine the number of sequences in the file
    n = len(records)

    ## instantiate a list to hold the pairwise alignment scores
    unique_distances = []

    ## compute unique pairwsie alignments
    j = 0
    while j < (n-1):
        query = records[j]
        for i in range(j+1, n):
            alignment = aligner.align(records[j], records[i])

            # harvest the score and length of the first alignment in the PairwiseAligner object
            score = alignment[0].score
            length = alignment[0].length

            # scale the score for the alignment length
            scaled_score = score/length

            # add the scaled score to the list of scores
            unique_distances.append(scaled_score)

        j = j + 1

    return unique_distances
    
def setbyset(file1, file2):
    
    # Load sequences - BioPython does all the work
    records1 = list(SeqIO.parse(file1, "fasta"))
    records2 = list(SeqIO.parse(file2, "fasta"))

    # create a pairwise aligner
    # You can select a more sophisticated protein alignment scoring matrix 
    # or a simple identity matrix. Comment one of these out to de-select.

    ## protein alignment scoring matrix
    #aligner = Align.PairwiseAligner(scoring = 'blastp')

    ## identity matrix
    aligner = Align.PairwiseAligner(match_score = 1.0)

    # align and harvest scores using designated aligner
    n = len(records2)
    unique_distances = []
    for record in records1:
        j = 0
        while j < n:
            alignment = aligner.align(record, records2[j])
            score = alignment[0].score
            length = alignment[0].length
            scaled_score = score / length
            unique_distances.append(scaled_score)
            j = j + 1
    
    # Convert to numpy for easy stats 
    unique_distances_array = np.array(unique_distances)
    
    # Print stats
    print(f"Mean distance: {np.mean(unique_distances_array):.4f}")
    print(f"Std deviation: {np.std(unique_distances_array):.4f}")
    print(f"Range: {np.min(unique_distances_array):.4f} - {np.max(unique_distances_array):.4f}")
    
    return unique_distances

# Run the single-set function
LEP = singleset(files[0])
ZEPnoLEP = singleset(files[2])
ZEPwLEP = singleset(files[1])

# run the cross-set function
LEPvZEPnoLEP = setbyset(files[0], files[2])
LEPvZEPwLEP = setbyset(files[0], files[1])
ZEPnoLEPvZEPwLEP = setbyset(files[2], files[1])

# plot the single set histograms together
plt.hist([LEP, ZEPnoLEP, ZEPwLEP], bins = 20, alpha = 0.7)
plt.legend(['LEP', 'ZEPnoLEP', 'ZEPwLEP'])
plt.xlabel('% identity')
plt.ylabel('count')
plt.title('Single-Set Pairwise Identity')
plt.savefig('SingleSetDiversity.png')
plt.show()

# plot the cross-set histograms together
plt.hist([LEPvZEPnoLEP, LEPvZEPwLEP, ZEPnoLEPvZEPwLEP], bins = 20, alpha = 0.7)
plt.legend(['LEP vs. ZEPnoLEP', 'LEP vs. ZEPwLEP', 'ZEPnoLEP vs. ZEPwLEP'])
plt.xlabel('% identity')
plt.ylabel('count')
plt.title('Cross-Set Pairwise Identity')
plt.savefig('CrossSetDiversity.png')
plt.show()
           
  