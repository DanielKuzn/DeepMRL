import sys
import os
import pyfaidx
import gzip
import subprocess

def split_and_fix(input_vcf, fasta_file, output_dir):
    # 1. Load the reference genome
    print(f"Loading FASTA index for {fasta_file}...")
    fasta = pyfaidx.Fasta(fasta_file)
    
    # 2. Create the output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    headers = []
    created_files = set()
    
    # Handle both compressed and uncompressed input VCFs
    open_func = gzip.open if input_vcf.endswith('.gz') else open
    
    print("Processing and splitting VCF...")
    with open_func(input_vcf, 'rt') as fin:
        for line in fin:
            # Save the headers
            if line.startswith('#'):
                headers.append(line)
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 8:
                continue
                
            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4]
            info = parts[7]
            
            # ==========================================
            # STEP A: FIX INDELS (-)
            # ==========================================
            if ref == '-' or alt == '-':
                pad_pos = pos - 1
                # pyfaidx uses 0-based indexing
                pad_base = str(fasta[chrom if chrom in fasta else chrom.replace("chr", "", 1)][pad_pos - 1]).upper()
                
                parts[1] = str(pad_pos) 
                
                if ref == '-': # Insertion
                    parts[3] = pad_base
                    parts[4] = pad_base + alt
                elif alt == '-': # Deletion
                    parts[3] = pad_base + ref
                    parts[4] = pad_base
                    
            fixed_line = '\t'.join(parts) + '\n'
            
            # ==========================================
            # STEP B: SPLIT BY INFO COLUMN (SAFE WRITE)
            # ==========================================
            safe_filename = info.replace('=', '_').replace(';', '_').strip()
            out_path = os.path.join(output_dir, f"{safe_filename}.vcf")
            
            if safe_filename not in created_files:
                with open(out_path, 'w') as f_out:
                    for h in headers:
                        f_out.write(h)
                    f_out.write(fixed_line)
                created_files.add(safe_filename)
                
            else:
                with open(out_path, 'a') as f_out:
                    f_out.write(fixed_line)

    # ==========================================
    # STEP C: SORT, BGZIP, AND TABIX
    # ==========================================
    print(f"\nGenerated {len(created_files)} raw VCF files. Now sorting, bgzipping, and indexing...")
    
    for i, safe_filename in enumerate(created_files, 1):
        raw_vcf = os.path.join(output_dir, f"{safe_filename}.vcf")
        sorted_vcf = os.path.join(output_dir, f"{safe_filename}_sorted.vcf")
        
        print(f"[{i}/{len(created_files)}] Post-processing {safe_filename}...")
        
        try:
            # 1. Sort: Grab headers first, then grab variants and sort them numerically by chr/pos
            sort_cmd = f"grep '^#' {raw_vcf} > {sorted_vcf} && grep -v '^#' {raw_vcf} | sort -V -k1,1 -k2,2n >> {sorted_vcf}"
            subprocess.run(sort_cmd, shell=True, check=True)
            
            # 2. Bgzip: Compress the sorted file (this automatically replaces it with .vcf.gz)
            bgzip_cmd = f"bgzip -f {sorted_vcf}"
            subprocess.run(bgzip_cmd, shell=True, check=True)
            
            # 3. Tabix: Create the .tbi index file
            gzipped_vcf = f"{sorted_vcf}.gz"
            tabix_cmd = f"tabix -p vcf {gzipped_vcf}"
            subprocess.run(tabix_cmd, shell=True, check=True)
            
            # 4. Cleanup: Remove the original unsorted raw file to save space
            os.remove(raw_vcf)
            
        except subprocess.CalledProcessError as e:
            print(f"Error processing {safe_filename}. Make sure bgzip and tabix are installed! Details: {e}")
            sys.exit(1)

    print(f"\nSuccess! All files in '{output_dir}' are ready for 5UTR_MRL.")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python split_and_fix_vcf.py <input_vcf> <reference_fasta> <output_directory>")
        sys.exit(1)
        
    input_vcf = sys.argv[1]
    fasta_file = sys.argv[2]
    output_dir = sys.argv[3]
    
    split_and_fix(input_vcf, fasta_file, output_dir)
