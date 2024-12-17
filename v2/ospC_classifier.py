# ospC_classifier.py
# Version: 2.0.0
# December 9, 2024
# - Michael J. Foster

import os
import re
import csv
import sys
import subprocess
import glob
import pandas
import pickle
import argparse
from math import floor
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Blast import NCBIXML
from Bio.SeqRecord import SeqRecord
from collections import defaultdict
from tqdm import tqdm
from pathlib import Path
from intervaltree import Interval, IntervalTree
from concurrent.futures import ProcessPoolExecutor, as_completed

def get_input_files(in_dir, ext):
    print(f'looking in {in_dir} for input files with extension: {ext}')
    files = glob.glob(f'{in_dir}/*.{ext}')
    if len(files) == 0:
        files = glob.glob(f'{in_dir}/**/*.{ext}', recursive=True)
    print(f'Input files found: {len(files)}')
    return files

######################################################################################################
def get_db_type(db_dir):
    """ Get the individual database for blast and the database type """
    command = ['blastdbcmd', '-list', f'{db_dir}', '-recursive',]
    results = subprocess.run(command, capture_output=True, text=True)
    dbs = []
    progs = []
    output = results.stdout
    for line in output.split('\n')[:-1]: # last line is empty so don't iterate to it!
        db_info = line.split(' ')
        print(db_info)
        db_name = db_info[0]
        db_type = db_info[1].lower()
        dbs.append(db_name)
        if db_type == 'protein':
            progs.append('blastx')
        elif db_type == 'nucleotide':
            progs.append('blastn')
    return list(zip(dbs, progs))

def get_blast_command(prog, input_file, output_path, database, job_threads):
    file_id = Path(input_file).stem
    output_file = f'{output_path}/{file_id}_blast_results.xml'
    command = [prog, '-query', input_file, '-db', database, 
               '-out', output_file, '-evalue', '1e-100', '-num_threads', job_threads, 
               '-outfmt', '5', '-max_target_seqs', '5', '-max_hsps', '10'] # '-task', f'"{prog}"',
    return command

######################################################################################################
def run_command(command):
    try:
        command = [str(arg) for arg in command]
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        return f"SUCCESS: {' '.join(command)}" if result.returncode == 0 else result.stderr
    except subprocess.CalledProcessError as e:
        return f"FAILURE: '{command}'\nerror: {e.stderr}"
    except Exception as e:
        return f"An unexpected error occurred: {str(e)}"

def progress_bar(futures):
    with tqdm(total=len(futures)) as pbar:
        for future in as_completed(futures):
            try:
                result = future.result()
                tqdm.write(result)
            except Exception as e:
                tqdm.write(f"Error: {e}")
            pbar.update(1)

def parallel_blast(num_workers, job_threads, prog, database, input_files, output_dir):
    print('Starting parallel_blast!')
    with ProcessPoolExecutor(max_workers=num_workers) as executor:
        futures = []
        #output_path = get_output_path(results_dir) BAD?
        for file in input_files:
            command = get_blast_command(prog, file, output_dir, database, job_threads)
            print(f'Queueing {prog} job for {file}!')
            futures.append(executor.submit(run_command, command))
        progress_bar(futures)

def get_results(results_dir):
    print(os.listdir(results_dir))
    return glob.glob(f'{results_dir}/**/*.xml', recursive=True)

def get_hits_table(hits):
    rows = []
    for contig, hits in hits.items():
        for hit in hits:
            rows.append(hit)
    df = pandas.DataFrame(rows)
    return df

def get_multiple_contig_hits(hits_df, assembly_id):
    """
    For assemblies with hits on multiple contigs, return the best hit for each contig.
    """
    assembly_hits = hits_df[hits_df['assembly_id'] == assembly_id]
    # Get best hit for each contig based on percent identity
    best_hits = assembly_hits.loc[assembly_hits.groupby('contig_id')['overall_percent_identity'].idxmax()]
    return best_hits

def parse_to_tsv(file, all_hits_file):
    hits = parse_blast_xml(file)
    hits_df = get_hits_table(hits)
    hits_df.to_csv(all_hits_file, sep='\t', index=False)

    if hits_df.empty:
        return pandas.DataFrame(), pandas.DataFrame(), f"No Hits found for: {Path(file).stem.split('_blast_results')[0]}"
    
    unique_contigs = hits_df['contig_id'].unique()
    
    if len(unique_contigs) == 1:
        # Single contig - get best hit
        best_hit = hits_df.loc[hits_df['overall_percent_identity'].idxmax()]
        status_message = f"single ospC for {Path(file).stem.split('_blast_results')[0]}"
        return pandas.DataFrame([best_hit]), pandas.DataFrame(), status_message
    else:
        # Multiple contigs - get best hit for each contig
        contaminated_hits = hits_df.loc[hits_df.groupby('contig_id')['overall_percent_identity'].idxmax()]
        status_message = f"Multiple hits found across multiple contigs for: {Path(file).stem.split('_blast_results')[0]}"
        return pandas.DataFrame(), contaminated_hits, status_message

def parallel_parse(cpus, results, db_name, results_dir):
    print('Starting parallel_parse!')
    
    results_dir = Path(results_dir)
    all_hits_dir = results_dir.joinpath('all_hits')
    all_hits_dir.mkdir(parents=True, exist_ok=True)
    
    clean_hits_file = results_dir.joinpath('all_best_hits.tsv')
    contaminated_hits_file = results_dir.joinpath('all_contaminated_hits.tsv')
    
    clean_hits_list = []
    contaminated_hits_list = []
    
    with ProcessPoolExecutor(max_workers=cpus) as executor:
        futures = []
        #output_path = get_output_path(output_dir)
        for file in results:
            output_stem  = Path(file).stem
            all_hits_file = f'{str(output_stem)}_all_hits.tsv'
            all_hits_path = str(all_hits_dir.joinpath(all_hits_file))
            print(f'Queueing parse job for {file}!')
            futures.append(executor.submit(parse_to_tsv, file, all_hits_path))
        
        with tqdm(total=len(futures)) as pbar:
            for future in as_completed(futures):
                try:
                    clean_hit, contaminated_hit, message = future.result()
                    if not clean_hit.empty:
                        clean_hits_list.append(clean_hit)
                    if not contaminated_hit.empty:
                        contaminated_hits_list.append(contaminated_hit)
                    tqdm.write(f"{Path(file).stem}: {message}")
                except Exception as e:
                    tqdm.write(f"Error: {e}")
                pbar.update(1)
        
        # Write clean hits
        if clean_hits_list:
            clean_hits = pandas.concat(clean_hits_list, ignore_index=True)
            clean_hits.to_csv(clean_hits_file, sep='\t', index=False)
        else:
            pandas.DataFrame().to_csv(clean_hits_file, sep='\t', index=False)
            
        # Write contaminated hits
        if contaminated_hits_list:
            contaminated_hits = pandas.concat(contaminated_hits_list, ignore_index=True)
            contaminated_hits.to_csv(contaminated_hits_file, sep='\t', index=False)
        else:
            pandas.DataFrame().to_csv(contaminated_hits_file, sep='\t', index=False)

#########

def calculate_percent_identity_and_coverage(alignment):
    total_identities = 0
    total_alignment_length = 0
    query_intervals = IntervalTree()
    subject_intervals = IntervalTree()

    for hsp in alignment.hsps:
        total_identities += hsp.identities
        total_alignment_length += hsp.align_length

        # Add HSP interval to the query and subject intervals
        query_start, query_end = sorted([hsp.query_start, hsp.query_end])
        subject_start, subject_end = sorted([hsp.sbjct_start, hsp.sbjct_end])

        query_intervals.addi(query_start, query_end)
        subject_intervals.addi(subject_start, subject_end)

    # Merge overlapping intervals to calculate the covered length
    ref_covered_length = sum(interval.length() for interval in subject_intervals)
    contig_covered_length = sum(interval.length() for interval in query_intervals)

    # Calculate overall percent identity
    overall_percent_identity = (total_identities / total_alignment_length) * 100 if total_alignment_length != 0 else 0

    return {
        "overall_percent_identity": overall_percent_identity,
        "query_covered_length": contig_covered_length,
        "ref_covered_length": ref_covered_length,
        "covered_intervals": [(interval.begin, interval.end) for interval in subject_intervals],
        "query_intervals": [(interval.begin, interval.end) for interval in query_intervals],
        "subject_hit_coords": [(hsp.sbjct_start, hsp.sbjct_end) for hsp in alignment.hsps]
    }

def parse_hit_id(hit_id):
    """ this is how strain and plasmid name are parsed from the ospc hit ID """
    gene_id_list = hit_id.strip().split('-')
    ospC_type = gene_id_list[-1]
    ref_id = gene_id_list[0].replace('>', '').replace('_OspC', '')
    
    return ref_id, ospC_type

def parse_blast_xml(xml_file, **kwargs):
    """ This is the new and improved blast results parsing function.
    - it takes kwargs for parsing_type which is either 'wp' or 'pf32'"""
    assembly_id = Path(xml_file).stem.replace('_blast_results', '')

    with open(xml_file, 'r') as handle:
        records = NCBIXML.parse(handle)

        # set up dict for intervals
        blast_hits = defaultdict(dict)

        for record in records:
            keys = [
                "assembly_id", "contig_id", "ref_id", "ospC_type", "query_length",
                "ref_length", "overall_percent_identity", "query_coverage_percentage",
                "query_covered_length", "ref_covered_length", "covered_intervals", "query_intervals", "subject_hit_coords",
            ]
            
            contig_id = record.query
            contig_length = record.query_length
            hsp_counter = 0

            if contig_id not in blast_hits:
                blast_hits[contig_id] = []
            
            hits = blast_hits[contig_id]

            if len(record.alignments) == 0:
                hits = dict(zip(keys, 'NaN'*len(keys)))
                
            for alignment in record.alignments:
                hit_id = alignment.hit_id
                ref_length = alignment.length

                ref_id, ospC_type = parse_hit_id(hit_id)
                
                results = {
                    "assembly_id": assembly_id,
                    "contig_id": contig_id,
                    "ref_id": ref_id,
                    "ospC_type": ospC_type,
                    "query_length": contig_length,
                    "ref_length": ref_length,
                }
                alignment_results = calculate_percent_identity_and_coverage(alignment)
                alignment_results['query_coverage_percent'] = alignment_results['query_covered_length'] / contig_length * 100
                results.update(alignment_results)
                hits.append(results)
                
    return blast_hits



#########    
## Define main function logic.
def main(args):
    # First things first, let's fix the input to path correctly within the container. 
    # User should not have to worry about anything other than binding the working directory and specifying locations.
    input_path = os.path.join('/data', args.input)
    output_path = os.path.join('/data', args.output)
    
    if not os.path.exists(input_path):
        parser.error("Must specify a directory containing genbanks or fastas")
    
    # determine how many parallel workers we're gonna spin up
    num_workers = floor(args.cpus/args.job_threads)
    
    print(f"Input directory: {args.input}")
    print(f"Output directory: {args.output}")
    print(f"CPUs: {args.cpus}")
    print(f"Job threads: {args.job_threads}")
    print(f"Databases: {args.db}")
    print(f"Skip BLAST?: {args.skip_blast}")
    print(f"Number of parallel workers: {num_workers}")
    
    # now lets get our dbs to run against
    dbs = get_db_type(args.db)
    print(f"Databases to run against: {dbs}")
    # ok now let's get our inputs.
    inputs = get_input_files(input_path, 'fna')
    print(f"Input files: {len(inputs)}")
    print('\n')
    
    if not os.path.exists(output_path):
        os.mkdir(output_path)
        print('creating output directory!\n')
    
    for db in dbs:
        db_path = db[0]
        prog = db[1]
        db_name = Path(db_path).stem
        results_dir = os.path.join(output_path, db_name,'xml_files')
        tables_dir = os.path.join(output_path, db_name,'tables')
        os.makedirs(results_dir, exist_ok=True)
        os.makedirs(tables_dir, exist_ok=True)
        if not args.skip_blast:
            parallel_blast(num_workers, args.job_threads, prog, db_path, inputs, results_dir)
        results = get_results(results_dir)
        parallel_parse(args.cpus, results, db_name, tables_dir)

            
    print("Finished!")
    return 0

if __name__ == "__main__":
    # Create the parser
    parser = argparse.ArgumentParser(prog = "ospC_classifier_v2",
                                     description = "Michael's handy dandy ospC type classifier")
    # Add the arguments
    parser.add_argument('--input',         required=True,  type=str, help='A directory containing the assemblies to be classified (FASTA... for now)')
    #parser.add_argument('annotations_dir',required=True,  type=str, help='The directory containing the annotations (genbanks)') # Not yet!
    parser.add_argument('--output',        required=True,  type=str, help='The directory for outputs')
    parser.add_argument('--cpus',          required=True,  type=int, help='How many cores we rippin')
    parser.add_argument('--job_threads',   required=False,  type=int, help='How many cores per job?', default=2)
    parser.add_argument('--db',            required=False, type=str, help='path to directory containing *all* blast databases to use in analysis', default='/db',)
    parser.add_argument('--skip_blast', action='store_true', required=False, help='Use this to only parse previously blasted alignments', default=False)
    # Parse the arguments
    args = parser.parse_args()
    print(args)
    main(args)
