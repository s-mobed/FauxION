from Bio import Entrez, SeqIO
from Bio.Seq import Seq
import time, os


"""
This script will fetch full genomes by providing accession numbers and then pull out
the VP1 region with overhangs using Q8/Y7 primers. Will create sabin and wildtype versions
and split them into separate folders. This script should be run in the references folder.

The script takes into account mismatches and uses a simple sliding window search to find
the primer positions. The script will search enterez if the genome is not already downloaded
so it doesn't spam the servers. Main script starts at line 107.
"""


# ENTREZ email
Entrez.email = "smobed@ic.ac.uk"

# fetch
def fetch_gen(accession):
    
    # check if accession is already downloaded
    if not f"{accession}.fasta" in os.listdir("sabins") or f"{accession}.fasta" in os.listdir("wildtype"):
        print(f'Fetching {accession}')
        with Entrez.efetch(db="nucleotide", id=accession, rettype="fasta", retmode="text") as handle:
            record = SeqIO.read(handle, "fasta")
        if "AY1842" in record.id:
            SeqIO.write(record, f"sabins/{accession}.fasta", "fasta")
        else:
            SeqIO.write(record, f"wildtype/{accession}.fasta", "fasta")
        # print(record)
        return record.seq.upper()
    
    # fetch from local file
    else:
        print(f"Found {accession} in records")
        if f"{accession}.fasta" in os.listdir("sabins"):
            record = SeqIO.read(F"sabins/{accession}.fasta","fasta")
            return record.seq.upper()
        else:
            record = SeqIO.read(F"wildtype/{accession}.fasta","fasta")
            return record.seq.upper()
        
# hamming distance
def hamming_distance(seq1,seq2):
    return sum(c1 != c2 for c1,c2 in zip(seq1,seq2))


# sliding window search
def sw_search(genome, primer, max_mismatch):
    primer_len = len(primer)
    best_pos = None
    best_mismatch = max_mismatch + 1

    for i in range(len(genome) - primer_len + 1):
        window = genome[i:i + primer_len]
        dist = hamming_distance(window, primer)

        if dist < best_mismatch:
            best_mismatch = dist
            best_pos = i 
            if dist == 0:
                break
    # print(best_mismatch)
    if best_mismatch <= max_mismatch:
        # print(best_pos)
        return best_pos
    return None

# finds amplicon product
def find_amplicon(genome, fwd_primer, rev_primer, max_mismatch):

    genome_str = str(genome)
    fwd = fwd_primer.upper()
    rev_rc = str(Seq(rev_primer.upper()).reverse_complement())

    fwd_pos = sw_search(genome_str, fwd, max_mismatch)
    if fwd_pos is None:
        print(f"forward primer not found")
        return None
        
    rev_pos = sw_search(genome_str, rev_rc, max_mismatch)
    if rev_pos is None:
        print(f"reverse primer not found")
        return None
    
    if rev_pos <= fwd_pos:
        print("reverse was found before forward")
        return None

    S = fwd_pos
    E = rev_pos + len(rev_rc)
    amplicon = genome[S:E]
    print(f"amplicon from {S} to {E}")

    if len(amplicon) < 700:
        print(f"amplicon too short: {len(amplicon)} bp")

    # print mismatches:
    fwd_mismatches = hamming_distance(genome_str[fwd_pos:fwd_pos + len(fwd)], fwd)
    rev_mismatches = hamming_distance(genome_str[rev_pos:rev_pos + len(rev_rc)], rev_rc)
    print(f"forward primer mismatches: {fwd_mismatches}, reverse primer mismatches: {rev_mismatches}")

    return amplicon

# main script
fwd_primer = "GGGTTTGTGTCAGCCTGTAATGA" #y7
rev_primer = "AAGAGGTCTCTRTTCCACAT" #q8
accesssions = ["AY184219","AY184220","AY184221"] # sabins 1 2 3

for accession in accesssions:
    if "AY1842" in accession:
        out_fasta = f"sabin_overhangs/{accession}_VP1_amplicon.fasta"
    else:
        out_fasta = f"wildtype_overhangs/{accession}_VP1_amplicon.fasta"

    genome = fetch_gen(accession)
    # print(genome)
    time.sleep(1) #request pause

    amplicon = find_amplicon(genome, fwd_primer, rev_primer, 3)
    if amplicon is None:
        print(f"amplicon not found for {accession}")
        continue

    with open(out_fasta, "w") as f:
        f.write(f">{accession}_vp1_amplicon len={len(amplicon)} description=vp1_region_with_overhangs\n")
        f.write(str(amplicon) + "\n")
