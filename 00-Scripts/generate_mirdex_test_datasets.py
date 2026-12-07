#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#******************************************************************************
#  
#   generate_mirdex_test_datasets.py
#
#   This program generates a complete, biologically coherent synthetic test
#   dataset for the Continuous Integration (CI) and validation of the
#   miRdeX-nf pipeline, supporting both raw sequencing reads (FASTQ) and
#   pre-computed count matrix (from_counts) workflows. To do this, a series
#   of procedures are carried out:
#   
#   1. Build a synthetic reference genome (FASTA).
#
#   Generate a synthetic chromosome containing 25 real Solanum lycopersicum
#   miRNA precursors (hairpins) embedded across both forward (+) and reverse
#   (-) strands, separated by random intergenic spacer regions.
#
#   2. Build harmonized miRNA reference databases (FASTA.GZ and CSV).
#
#   Generate compressed mature and hairpin FASTA files for miRBase, PmiREN,
#   and sRNAanno using the exact precursor and mature sequences embedded in
#   the synthetic genome, along with control species (Arabidopsis thaliana,
#   Oryza sativa) and a harmonized species ID reference table.
#
#   3. Simulate small RNA-seq libraries (FASTQ.GZ), raw count matrix (TSV),
#      project metadata, and pipeline samplesheets.
#
#   Generate 6 paired-condition libraries (3 Control vs. 3 Treated) containing
#   differentially expressed (UP/DOWN) and housekeeping (STABLE) miRNAs,
#   canonical reads, 5'/3' templated isomiRs, non-templated additions (NTAs),
#   3' Illumina adapters, and background sequencing noise. Simultaneously
#   aggregate the clean trimmed sequences into a raw count matrix
#   (TEST01_1.raw.tsv) and write both samplesheet.csv and
#   samplesheet_counts.csv pointing to the repository's main branch by default.
#
#
#   Authors: Antonio Gonzalez Sanchez
#   Date: 05/12/2026
#   Version: 1.1
#
#******************************************************************************


## IMPORT MODULES

import argparse
from collections import Counter
import gzip
import os
import random
import sys
from time import time


## GLOBAL CONSTANTS & BIOLOGICAL DEFINITIONS

# Resolve repository root automatically (parent directory of 00-Scripts/)
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, '..'))
DEFAULT_BASE_URL = 'https://raw.githubusercontent.com/antoglz/miRdeX-nf-test-datasets/main'

# Sequencing parameters (Illumina RNA_RT_Primer / RPI1 adapter present in assets/illumina_adapters.fa)
ADAPTER_3P = 'TGGAATTCTCGGGTGCCAAGG'
READ_LEN = 50
MIN_TRIMMED_LEN = 15
COMPLEMENT = str.maketrans('ACGT', 'TGCA')

# 25 real Solanum lycopersicum miRNAs with simulated expression profiles
MIRNAS_SLY = [
    # --- 8 UP-REGULATED in Treated (~35 vs ~350 reads) ---
    ('sly-miR156a-5p', 'UUGACAGAAGAUAGAGAGCAC', 'UP', '+'),
    ('sly-miR160a-5p', 'UGCCUGGCUCCCUGUAUGCCA', 'UP', '+'),
    ('sly-miR164a-5p', 'UGGAGAAGCAGGGCACGUGCA', 'UP', '-'),
    ('sly-miR166a-3p', 'UCGGACCAGGCUUCAUUCCCCU', 'UP', '+'),
    ('sly-miR167a-5p', 'UGAAGCUGCCAGCAUGAUCUAA', 'UP', '-'),
    ('sly-miR168a-5p', 'UCGCUUGGUGCAGGUCGGGAC', 'UP', '+'),
    ('sly-miR171a-3p', 'UGAUUGAGCCGUGCCAAUAUC', 'UP', '+'),
    ('sly-miR172a-3p', 'AGAAUCUUGAUGAUGCUGCAU', 'UP', '-'),

    # --- 7 DOWN-REGULATED in Treated (~350 vs ~35 reads) ---
    ('sly-miR319a-3p', 'CUUGGACUGAAGGGAGCUCC', 'DOWN', '+'),
    ('sly-miR390a-5p', 'AAGCUCAGGAGGGAUAGCACC', 'DOWN', '-'),
    ('sly-miR393-5p',  'UCCAAAGGGAUCGCAUUGAUCCUG', 'DOWN', '+'),
    ('sly-miR394-5p',  'UUGGCAUUCUGUCCACCUCC', 'DOWN', '+'),
    ('sly-miR396a-5p', 'UUCCACAGCUUUCUUGAACUG', 'DOWN', '-'),
    ('sly-miR398a-3p', 'UAUGUUCUCAGGUCGCCCCUG', 'DOWN', '+'),
    ('sly-miR408-3p',  'UGCACUGCCUCUUCCCUGGCU', 'DOWN', '-'),

    # --- 10 STABLE / HOUSEKEEPING (~180 vs ~180 reads) ---
    ('sly-miR159-3p',  'UUUGGAUUGAAGGGAGCUCUA', 'STABLE', '+'),
    ('sly-miR162-3p',  'UCGAUAAACCUCUGCAUCCAG', 'STABLE', '+'),
    ('sly-miR169a-5p', 'CAGCCAAGGAUGACUUGCCGG', 'STABLE', '-'),
    ('sly-miR395a-5p', 'CUGAAGUGUUUGGGGGAACUCC', 'STABLE', '+'),
    ('sly-miR397-5p',  'AUUGAGUGCAGCGUUGAUGACAU', 'STABLE', '+'),
    ('sly-miR399-3p',  'UGCCAAAGGAGAGUUGCCCUA', 'STABLE', '-'),
    ('sly-miR403-3p',  'CUAGAUUCACGCACAAGCUCG', 'STABLE', '+'),
    ('sly-miR482a-3p', 'UUUCCAAUUCCACCCAUUCCUA', 'STABLE', '+'),
    ('sly-miR530-5p',  'UGCAUUUGCACCUGCACCUU', 'STABLE', '-'),
    ('sly-miR827-3p',  'UUAGAUGAACAUCAACAAACA', 'STABLE', '+'),
]

# Additional non-target species to verify multi-species filtering in reference databases
EXTRA_DB_MIRNAS = [
    {
        'sp': 'ath',
        'sp_name': 'Arabidopsis thaliana',
        'mir': 'ath-miR156a',
        'arm': '5p',
        'mat_rna': 'UGACAGAAGAGAGUGAGCAC',
        'star_rna': 'GCUCACUGCUCUUUCUGUCAGA',
        'hp_rna': 'CAGAGAGAGAGUGACAGAAGAGAGUGAGCACUUGAUGUGAUUUGUGUUCUGCUCACUGCUCUUUCUGUCAGACUCUCUCUUU',
        'dbs': ['mirbase']
    },
    {
        'sp': 'osa',
        'sp_name': 'Oryza sativa',
        'mir': 'osa-miR168a',
        'arm': '5p',
        'mat_rna': 'UCGCUUGGUGCAGAUCGGGAC',
        'star_rna': 'CCCGCCUUGCAUCAACUGAAU',
        'hp_rna': 'GCAUCGAUCGUCGCUUGGUGCAGAUCGGGACUUGGAAUUCCGGAAUUCCCGCCUUGCAUCAACUGAAUCGAUCGAUGC',
        'dbs': ['pmiren', 'srnaanno']
    }
]

# Experimental design: 3 Control replicates ('None') vs. 3 Treated replicates ('tomv')
SAMPLES = [
    ('SRR990001', 'None', 1),
    ('SRR990002', 'None', 2),
    ('SRR990003', 'None', 3),
    ('SRR990004', 'tomv', 1),
    ('SRR990005', 'tomv', 2),
    ('SRR990006', 'tomv', 3),
]


## FUNCTIONS

### 1. SEQUENCE MANIPULATION FUNCTIONS

def reverse_complement(seq: str) -> str:
    '''
    This function returns the reverse complement of a DNA sequence.

    Parameters
    ----------
    seq : str
        Input DNA sequence in 5' -> 3' orientation.

    Returns
    -------
    str
        Reverse complement DNA sequence.
    '''
    return seq.translate(COMPLEMENT)[::-1]


def generate_random_dna(length: int) -> str:
    '''
    This function generates a random DNA sequence of a specified length.

    Parameters
    ----------
    length : int
        Desired nucleotide length of the DNA sequence.

    Returns
    -------
    str
        Randomly generated DNA string composed of A, C, G, and T.
    '''
    return ''.join(random.choices('ACGT', k=length))


def build_synthetic_hairpin(mature_dna: str, arm: str) -> tuple:
    '''
    This function constructs a realistic stem-loop precursor (~95 nt)
    containing the mature miRNA sequence in its corresponding arm (5p or 3p)
    and a partially complementary miRNA* (star) sequence.

    Parameters
    ----------
    mature_dna : str
        Mature miRNA sequence in DNA alphabet.
    arm : str
        Precursor arm where the mature miRNA is located ('5p' or '3p').

    Returns
    -------
    tuple
        A tuple containing:
        - hairpin_dna (str): Full precursor sequence in 5' -> 3' DNA format.
        - star_dna (str): Complementary miRNA* sequence in DNA format.
        - m_offset (int): 0-based start offset of the mature miRNA within the hairpin.
    '''
    flank_5p = generate_random_dna(15)
    loop = ('UUCG' + generate_random_dna(10) + 'CGAA').replace('U', 'T')

    # Build miRNA* with realistic mismatches at positions 4 and 12
    star_bases = list(reverse_complement(mature_dna))
    if len(star_bases) > 10:
        star_bases[3] = 'A' if star_bases[3] != 'A' else 'G'
        star_bases[11] = 'T' if star_bases[11] != 'T' else 'C'
    star_dna = ''.join(star_bases)
    flank_3p = generate_random_dna(15)

    # Assemble precursor in 5' -> 3' orientation depending on mature arm
    if arm == '3p':
        hairpin_dna = flank_5p + star_dna + loop + mature_dna + flank_3p
        m_offset = len(flank_5p) + len(star_dna) + len(loop)
    else:
        hairpin_dna = flank_5p + mature_dna + loop + star_dna + flank_3p
        m_offset = len(flank_5p)

    return hairpin_dna, star_dna, m_offset


### 2. GENOME AND DATABASE GENERATION FUNCTIONS

def create_directory_structure(repo_root: str) -> dict:
    '''
    This function creates the standardized directory hierarchy required for
    the miRdeX-nf test dataset repository, separating raw sequencing libraries
    and pre-computed count matrices under 03-Input/.

    Parameters
    ----------
    repo_root : str
        Absolute path to the root directory of the test dataset repository.

    Returns
    -------
    dirs : dict
        Dictionary mapping logical resource names to their absolute directory paths.
    '''
    dirs = {
        'samplesheet':    os.path.join(repo_root, '01-Samplesheet'),
        'metadata':       os.path.join(repo_root, '02-Metadata'),
        'input_root':     os.path.join(repo_root, '03-Input'),
        'libraries':      os.path.join(repo_root, '03-Input', '01-Libraries', '01-Raw'),
        'count_matrices': os.path.join(repo_root, '03-Input', '02-Count_matrices'),
        'db_root':        os.path.join(repo_root, '04-References', '01-Databases'),
        'mirbase':        os.path.join(repo_root, '04-References', '01-Databases', 'miRBase'),
        'pmiren':         os.path.join(repo_root, '04-References', '01-Databases', 'PmiREN'),
        'srnaanno':       os.path.join(repo_root, '04-References', '01-Databases', 'sRNAanno'),
        'genomes':        os.path.join(repo_root, '04-References', '02-Genomes'),
    }

    for folder_path in dirs.values():
        os.makedirs(folder_path, exist_ok=True)

    return dirs


def build_synthetic_genome(dirs: dict) -> tuple:
    '''
    This function generates a synthetic reference chromosome FASTA file
    embedding all target miRNA precursors across both genomic strands, and
    returns their exact genomic coordinates and database records.

    Parameters
    ----------
    dirs : dict
        Dictionary containing the target directory paths.

    Returns
    -------
    tuple
        A tuple containing:
        - full_chrom (str): Complete nucleotide sequence of the synthetic chromosome.
        - mature_genomic_context (dict): 0-based coordinates and strand per miRNA.
        - sly_db_records (list): Structured records to populate reference databases.
    '''
    chrom_name = 'chr1_test'
    chrom_seq_parts = [generate_random_dna(500)]
    current_pos = 500
    mature_genomic_context = {}
    sly_db_records = []

    for idx, (full_name, rna_seq, group, strand) in enumerate(MIRNAS_SLY, start=1):
        base_mir = full_name.rsplit('-', 1)[0]
        arm = full_name.rsplit('-', 1)[1]
        star_arm = '3p' if arm == '5p' else '5p'

        mature_dna = rna_seq.replace('U', 'T')
        hairpin_plus, star_dna, m_offset = build_synthetic_hairpin(mature_dna, arm)
        hp_len = len(hairpin_plus)
        m_len = len(mature_dna)

        # Insert precursor on the designated strand and record 0-based coordinates
        if strand == '+':
            seq_to_insert = hairpin_plus
            m_start_0 = current_pos + m_offset
            m_end_0 = m_start_0 + m_len
        else:
            seq_to_insert = reverse_complement(hairpin_plus)
            m_end_0 = current_pos + hp_len - m_offset
            m_start_0 = m_end_0 - m_len

        chrom_seq_parts.append(seq_to_insert)
        current_pos += hp_len
        mature_genomic_context[full_name] = (m_start_0, m_end_0, strand)

        # Add intergenic spacer sequence
        spacer = generate_random_dna(400)
        chrom_seq_parts.append(spacer)
        current_pos += len(spacer)

        # Distribute miRNAs across the three databases with realistic overlap
        if idx <= 10:
            target_dbs = ['mirbase', 'pmiren', 'srnaanno']
        elif idx <= 18:
            target_dbs = ['pmiren', 'srnaanno']
        else:
            target_dbs = ['srnaanno']

        sly_db_records.append({
            'idx': idx,
            'sp': 'sly',
            'sp_name': 'Solanum lycopersicum',
            'mir': base_mir,
            'arm': arm,
            'star_arm': star_arm,
            'mat_rna': rna_seq,
            'star_rna': star_dna.replace('T', 'U'),
            'hp_rna': hairpin_plus.replace('T', 'U'),
            'dbs': target_dbs,
        })

    # Write synthetic chromosome to FASTA format (80 characters per line)
    full_chrom = ''.join(chrom_seq_parts)
    genome_path = os.path.join(dirs['genomes'], 'sly_genome_test.fa')

    with open(genome_path, 'w') as f_genome:
        f_genome.write(f'>{chrom_name} Synthetic test chromosome for miRdeX-nf\n')
        for i in range(0, len(full_chrom), 80):
            f_genome.write(full_chrom[i:i + 80] + '\n')

    return full_chrom, mature_genomic_context, sly_db_records


def build_reference_databases(dirs: dict, sly_db_records: list) -> None:
    '''
    This function writes the compressed mature and precursor FASTA files
    (.fa.gz) for miRBase, PmiREN, and sRNAanno following each database's
    native header syntax, and generates the minimal species_ids_ref.csv file.

    Parameters
    ----------
    dirs : dict
        Dictionary containing the target directory paths.
    sly_db_records : list
        List of dictionaries containing target miRNA records for S. lycopersicum.
    '''
    db_paths = {
        'mirbase': (
            os.path.join(dirs['mirbase'], 'mirbase_mature.fa.gz'),
            os.path.join(dirs['mirbase'], 'mirbase_hairpin.fa.gz')
        ),
        'pmiren': (
            os.path.join(dirs['pmiren'], 'pmiren_mature.fa.gz'),
            os.path.join(dirs['pmiren'], 'pmiren_hairpin.fa.gz')
        ),
        'srnaanno': (
            os.path.join(dirs['srnaanno'], 'srnaanno_mature.fa.gz'),
            os.path.join(dirs['srnaanno'], 'srnaanno_hairpin.fa.gz')
        ),
    }

    handles = {
        db: (gzip.open(paths[0], 'wt'), gzip.open(paths[1], 'wt'))
        for db, paths in db_paths.items()
    }

    try:
        # 1. Write Solanum lycopersicum records
        for rec in sly_db_records:
            idx = rec['idx']
            mir = rec['mir']
            sp_name = rec['sp_name']

            if 'mirbase' in rec['dbs']:
                fm, fh = handles['mirbase']
                fm.write(f">{mir}-{rec['arm']} MIMAT00079{idx:02d} {sp_name} miRNA\n{rec['mat_rna']}\n")
                fm.write(f">{mir}-{rec['star_arm']} MIMAT00354{idx:02d} {sp_name} miRNA\n{rec['star_rna']}\n")
                fh.write(f">{mir} MI00083{idx:02d} {sp_name} stem-loop\n{rec['hp_rna']}\n")

            if 'pmiren' in rec['dbs']:
                fm, fh = handles['pmiren']
                fm.write(f">{mir}-{rec['arm']}|PMIRE01120{idx:02d}|{sp_name}\n{rec['mat_rna']}\n")
                fm.write(f">{mir}-{rec['star_arm']}|PMIRE01125{idx:02d}|{sp_name}\n{rec['star_rna']}\n")
                fh.write(f">{mir}|PMIRE_HP_01120{idx:02d}|{sp_name}\n{rec['hp_rna']}\n")

            if 'srnaanno' in rec['dbs']:
                fm, fh = handles['srnaanno']
                fm.write(f">{mir}-Known-{idx}-mature {sp_name}\n{rec['mat_rna']}\n")
                fm.write(f">{mir}-Known-{idx}-star {sp_name}\n{rec['star_rna']}\n")
                fh.write(f">{mir}-Known-{idx}-precursor {sp_name}\n{rec['hp_rna']}\n")

        # 2. Write non-target control species records
        for extra in EXTRA_DB_MIRNAS:
            mir = extra['mir']
            sp_name = extra['sp_name']
            star_arm = '3p' if extra['arm'] == '5p' else '5p'

            if 'mirbase' in extra['dbs']:
                fm, fh = handles['mirbase']
                fm.write(f">{mir}-{extra['arm']} MIMAT0000166 {sp_name} miRNA\n{extra['mat_rna']}\n")
                fm.write(f">{mir}-{star_arm} MIMAT0031870 {sp_name} miRNA\n{extra['star_rna']}\n")
                fh.write(f">{mir} MI0000178 {sp_name} stem-loop\n{extra['hp_rna']}\n")

            if 'pmiren' in extra['dbs']:
                fm, fh = handles['pmiren']
                fm.write(f">{mir}-{extra['arm']}|PMIRE0045101|{sp_name}\n{extra['mat_rna']}\n")
                fm.write(f">{mir}-{star_arm}|PMIRE0045102|{sp_name}\n{extra['star_rna']}\n")
                fh.write(f">{mir}|PMIRE_HP_0045101|{sp_name}\n{extra['hp_rna']}\n")

            if 'srnaanno' in extra['dbs']:
                fm, fh = handles['srnaanno']
                fm.write(f">{mir}-Known-3-mature {sp_name}\n{extra['mat_rna']}\n")
                fm.write(f">{mir}-Known-3-star {sp_name}\n{extra['star_rna']}\n")
                fh.write(f">{mir}-Known-3-precursor {sp_name}\n{extra['hp_rna']}\n")

    finally:
        for fm, fh in handles.values():
            fm.close()
            fh.close()

    # 3. Write minimal species_ids_ref.csv
    species_ids_rows = [
        'species,mirbase,pmiren,srnaanno,final_id',
        'Arabidopsis thaliana,ath,ath,ath,ath',
        'Oryza sativa,osa,osa,osa,osa',
        'Solanum lycopersicum,sly,sly,sly,sly',
    ]
    species_ids_path = os.path.join(dirs['db_root'], 'species_ids_ref.csv')
    with open(species_ids_path, 'w') as f_sp:
        f_sp.write('\n'.join(species_ids_rows) + '\n')


### 3. SEQUENCING LIBRARIES, COUNT MATRIX, METADATA AND SAMPLESHEETS

def simulate_isomir_read(full_chrom: str, m_start_0: int, m_end_0: int, strand: str) -> str:
    '''
    This function extracts a simulated small RNA insert from the synthetic
    chromosome, generating canonical miRNAs (70%), 5'/3' templated isomiRs
    (20%), and 3' non-templated additions (10%).

    Parameters
    ----------
    full_chrom : str
        Complete nucleotide sequence of the synthetic chromosome.
    m_start_0 : int
        0-based genomic start coordinate of the canonical mature miRNA.
    m_end_0 : int
        0-based genomic end coordinate of the canonical mature miRNA.
    strand : str
        Genomic strand ('+' or '-').

    Returns
    -------
    seq : str
        Simulated small RNA insert sequence in DNA format.
    '''
    rand_val = random.random()
    d5, d3, nta = 0, 0, ''

    if rand_val < 0.70:
        pass
    elif rand_val < 0.80:
        d3 = random.choice([-1, 1])
    elif rand_val < 0.90:
        d5 = random.choice([-1, 1])
    else:
        nta = random.choice(['A', 'T', 'AA'])

    if strand == '+':
        seq = full_chrom[m_start_0 + d5 : m_end_0 + d3] + nta
    else:
        subseq = full_chrom[m_start_0 - d3 : m_end_0 - d5]
        seq = reverse_complement(subseq) + nta

    return seq


def format_fastq_read(insert_seq: str) -> tuple:
    '''
    This function attaches the 3' Illumina adapter to a small RNA insert,
    pads/trims the read to READ_LEN nucleotides, and generates realistic
    Phred+33 quality scores.

    Parameters
    ----------
    insert_seq : str
        Simulated small RNA insert sequence.

    Returns
    -------
    tuple
        A tuple containing:
        - read (str): Fixed-length sequencing read.
        - qual (str): Corresponding Phred+33 quality string.
    '''
    raw_read = insert_seq + ADAPTER_3P
    if len(raw_read) < READ_LEN:
        raw_read += generate_random_dna(READ_LEN - len(raw_read))

    read = raw_read[:READ_LEN]
    qual = ''.join(random.choices('FGHI', k=READ_LEN - 5)) + ''.join(random.choices('BCDE', k=5))
    return read, qual


def build_inputs_and_metadata(dirs: dict, full_chrom: str,
                              mature_genomic_context: dict, base_url: str) -> None:
    '''
    This function generates:
      1. Compressed FASTQ libraries (03-Input/01-Libraries/01-Raw/SRR99000*.fastq.gz)
      2. Raw count matrix (03-Input/02-Count_matrices/TEST01_1.raw.tsv)
      3. Project metadata table (02-Metadata/sly_m_TEST01.tsv)
      4. Standard samplesheet (01-Samplesheet/samplesheet.csv)
      5. Count-matrix samplesheet (01-Samplesheet/samplesheet_counts.csv)

    Parameters
    ----------
    dirs : dict
        Dictionary containing the target directory paths.
    full_chrom : str
        Complete nucleotide sequence of the synthetic chromosome.
    mature_genomic_context : dict
        Dictionary mapping each miRNA name to its genomic coordinates and strand.
    base_url : str
        Base URL or local directory path prepended to file paths in samplesheets.
    '''
    metadata_header = [
        'Group', 'Species', 'Project', 'Run', 'Treatment', 'Replicate', 'Level',
        'Time', 'Cultivar', 'Tissue', 'Stage', 'Genotype', 'Batch', 'Test',
        'Design', 'DesignRef', 'DesignRed', 'Contrast'
    ]
    metadata_rows = ['\t'.join(metadata_header)]
    samplesheet_fastq_rows = ['Id,File,Metadata,Genome,Group']

    metadata_rel = '02-Metadata/sly_m_TEST01.tsv'
    genome_rel = '04-References/02-Genomes/sly_genome_test.fa'
    matrix_rel = '03-Input/02-Count_matrices/TEST01_1.raw.tsv'
    prefix = f"{base_url.rstrip('/')}/" if base_url else ''

    # Store per-sample sequence counts to build a biologically identical count matrix
    sample_seq_counts = {}
    all_valid_seqs = set()

    for run_id, treatment, rep in SAMPLES:
        reads = []
        seq_counter = Counter()

        # 1. Simulate miRNA and isomiR reads according to condition group
        for full_name, _, group, strand in MIRNAS_SLY:
            m_start_0, m_end_0, _ = mature_genomic_context[full_name]

            if group == 'UP':
                base_depth = 35 if treatment == 'None' else 350
            elif group == 'DOWN':
                base_depth = 350 if treatment == 'None' else 35
            else:
                base_depth = 180

            count = max(10, int(random.gauss(base_depth, base_depth * 0.08)))
            for _ in range(count):
                iso_seq = simulate_isomir_read(full_chrom, m_start_0, m_end_0, strand)
                reads.append(format_fastq_read(iso_seq))
                if len(iso_seq) >= MIN_TRIMMED_LEN:
                    seq_counter[iso_seq] += 1

        # 2. Add background genomic fragments (kept in count matrix if >= MIN_TRIMMED_LEN)
        for _ in range(250):
            bg_seq = generate_random_dna(random.randint(18, 24))
            reads.append(format_fastq_read(bg_seq))
            if len(bg_seq) >= MIN_TRIMMED_LEN:
                seq_counter[bg_seq] += 1

        # 3. Add short low-quality reads (< MIN_TRIMMED_LEN; discarded after trimming)
        for _ in range(50):
            short_seq = generate_random_dna(random.randint(5, 12))
            reads.append(format_fastq_read(short_seq))

        random.shuffle(reads)
        sample_seq_counts[run_id] = seq_counter
        all_valid_seqs.update(seq_counter.keys())

        # 4. Write compressed FASTQ library
        fq_rel = f'03-Input/01-Libraries/01-Raw/{run_id}.fastq.gz'
        fq_path = os.path.join(dirs['libraries'], f'{run_id}.fastq.gz')
        with gzip.open(fq_path, 'wt') as f_fq:
            for i, (r_seq, q_str) in enumerate(reads, start=1):
                f_fq.write(f'@{run_id}.{i} {i} length={READ_LEN}\n{r_seq}\n+\n{q_str}\n')

        # 5. Append sample row to metadata and FASTQ samplesheet
        meta_row = [
            '1', 'Solanum lycopersicum', 'TEST01', run_id, treatment, str(rep),
            'L.0', 'T.0', 'alisa-craig', 'leaves', 'D.0', 'G.0', 'B.0',
            'Wald', '~ Treatment', 'Treatment(None)', 'DR.0', 'CT.0'
        ]
        metadata_rows.append('\t'.join(meta_row))

        samplesheet_fastq_rows.append(
            f'{run_id},{prefix}{fq_rel},{prefix}{metadata_rel},{prefix}{genome_rel},'
        )

    # 6. Write project metadata file
    with open(os.path.join(dirs['metadata'], 'sly_m_TEST01.tsv'), 'w') as f_meta:
        f_meta.write('\n'.join(metadata_rows) + '\n')

    # 7. Write aggregated raw count matrix (TEST01_1.raw.tsv) sorted by total abundance
    run_ids = [s[0] for s in SAMPLES]
    sorted_seqs = sorted(
        all_valid_seqs,
        key=lambda s: (-sum(sample_seq_counts[r][s] for r in run_ids), s)
    )

    matrix_path = os.path.join(dirs['count_matrices'], 'TEST01_1.raw.tsv')
    with open(matrix_path, 'w') as f_mat:
        f_mat.write('seq\t' + '\t'.join(run_ids) + '\n')
        for seq in sorted_seqs:
            counts_str = '\t'.join(str(sample_seq_counts[r][seq]) for r in run_ids)
            f_mat.write(f'{seq}\t{counts_str}\n')

    # 8. Write FASTQ samplesheet (samplesheet.csv)
    with open(os.path.join(dirs['samplesheet'], 'samplesheet.csv'), 'w') as f_ss:
        f_ss.write('\n'.join(samplesheet_fastq_rows) + '\n')

    # 9. Write Count-Matrix samplesheet (samplesheet_counts.csv)
    samplesheet_counts_rows = [
        'Id,File,Metadata,Genome,Group',
        f'TEST01,{prefix}{matrix_rel},{prefix}{metadata_rel},{prefix}{genome_rel},1'
    ]
    with open(os.path.join(dirs['samplesheet'], 'samplesheet_counts.csv'), 'w') as f_ssc:
        f_ssc.write('\n'.join(samplesheet_counts_rows) + '\n')


## MAIN PROGRAM

def main():
    '''
    Main program
    '''
    parser = argparse.ArgumentParser(
        prog='generate_mirdex_test_datasets.py',
        description='''This program generates the complete synthetic dataset
                       structure (reference genome, harmonized miRNA databases,
                       small RNA-seq FASTQ libraries, aggregated raw count matrix,
                       project metadata, and pipeline samplesheets) required for
                       automated CI testing of the miRdeX-nf pipeline.''',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )

    parser.add_argument(
        '-o', '--outdir',
        type=str,
        default=DEFAULT_REPO_ROOT,
        help='Root output directory where the dataset folders will be generated.'
    )
    parser.add_argument(
        '-u', '--base-url',
        type=str,
        default=DEFAULT_BASE_URL,
        help='Base URL or local directory path prepended to file paths in samplesheets.'
    )
    parser.add_argument(
        '-s', '--seed',
        type=int,
        default=42,
        help='Random seed for reproducible synthetic dataset generation.'
    )
    parser.add_argument(
        '--version',
        action='version',
        version='%(prog)s 1.1'
    )

    args = parser.parse_args()

    ###########################################################################
    #                        1. INITIALIZE ENVIRONMENT                        #
    ###########################################################################

    t_ini = time()
    random.seed(args.seed)
    repo_root = os.path.abspath(args.outdir)

    print('\nGENERATING SYNTHETIC CI TEST DATASETS FOR miRdeX-nf.\n')
    print(f'Target root directory : {repo_root}')
    print(f'Samplesheet base URL  : {args.base_url}')
    print(f'Random seed           : {args.seed}\n')
    sys.stdout.flush()

    try:
        dirs = create_directory_structure(repo_root)
    except Exception as error:
        print('ERROR: Unable to create the output directory structure.')
        print(f'ERROR:\n{error}\n')
        sys.exit(1)

    ###########################################################################
    #                        2. BUILD SYNTHETIC GENOME                        #
    ###########################################################################

    print('1. Building synthetic reference genome (sly_genome_test.fa)...')
    sys.stdout.flush()
    full_chrom, mature_genomic_context, sly_db_records = build_synthetic_genome(dirs)
    print('DONE!\n')
    sys.stdout.flush()

    ###########################################################################
    #                    3. BUILD REFERENCE MIRNA DATABASES                   #
    ###########################################################################

    print('2. Building harmonized miRNA databases (miRBase, PmiREN, sRNAanno)...')
    sys.stdout.flush()
    build_reference_databases(dirs, sly_db_records)
    print('DONE!\n')
    sys.stdout.flush()

    ###########################################################################
    #         4. GENERATE LIBRARIES, COUNT MATRIX, METADATA & SAMPLESHEETS    #
    ###########################################################################

    print('3. Simulating FASTQ libraries, count matrix, metadata, and samplesheets...')
    sys.stdout.flush()
    build_inputs_and_metadata(dirs, full_chrom, mature_genomic_context, args.base_url)
    print('DONE!\n')
    sys.stdout.flush()

    t_end = time()
    print(f'All test datasets generated successfully in {t_end - t_ini:.2f} s!\n')


## CALL THE MAIN PROGRAM

if __name__ == '__main__':
    '''
    Call to the main program
    '''
    main()