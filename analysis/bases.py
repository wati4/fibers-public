"""
Python script to organize output data by base numbers.

Takes as arguments input directory with files vxx-yy-aut.txt, output directory

Polytopes are organized by base number in directories/files /base_ID/base_ID-nn.txt; within each file, polytopes are ordered by xx (number of vertices), yy (file index); for a given base_ID, index nn used to break up files into 1000000 polytope groups.

Script by WT with help from Claude

"""

import os
import sys
import ast
import re
import glob

def extract_file_numbers(filename):
    """Extract the n and m values from a filename of format 'vn-m-aut.txt'."""
    match = re.match(r'v(\d+)-(\d+)-aut\.txt', filename)
    if match:
        n = int(match.group(1))
        m = int(match.group(2))
        return n, m
    return None, None

def get_sorted_input_files(input_dir):
    """Get all input files sorted by n then m values."""
    files = []
    
    # Find all matching files
    pattern = os.path.join(input_dir, "v[0-9][0-9]-[0-9]*-aut.txt")
    for filepath in glob.glob(pattern):
        filename = os.path.basename(filepath)
        n, m = extract_file_numbers(filename)
        if n is not None and m is not None:
            files.append((filepath, n, m))
    
    # Sort by n then m
    sorted_files = sorted(files, key=lambda x: (x[1], x[2]))
    return [f[0] for f in sorted_files]

def process_files(input_dir, output_dir):
    """Process all input files and organize by base numbers."""
    # Get sorted input files
    input_files = get_sorted_input_files(input_dir)
    
    # Track statistics
    total_entries = 0
    base_files_created = set()
    
    # Track entries per base for file splitting
    base_counters = {}  # Format: {base_number: count}
    
    print(f"Processing {len(input_files)} files in numerical order...")
    
    # Process each file in order
    for input_file in input_files:
        filename = os.path.basename(input_file)
        print(f"Processing {filename}...")
        
        with open(input_file, 'r') as f:
            for line_num, line in enumerate(f, 1):
                try:
                    # Remove trailing comma if present
                    line = line.strip()
                    if line.endswith(','):
                        line = line[:-1]
                    
                    # Parse the entry
                    entry = ast.literal_eval(line)
                    
                    # Check if it has fibration structures
                    if len(entry) >= 4 and entry[2] > 0 and entry[3]:
                        fibration_structures = entry[3]
                        
                        # Group structures by base number
                        base_structures = {}
                        
                        for structure in fibration_structures:
                            if len(structure) >= 5:
                                # Extract base number (second element)
                                base_number = structure[1]
                                
                                # Ensure base number is valid (between 1 and 61539)
                                if 1 <= base_number <= 61539:
                                    if base_number not in base_structures:
                                        base_structures[base_number] = []
                                    base_structures[base_number].append(structure)
                        
                        # Process each base number
                        for base_number, structures in base_structures.items():
                            if base_number not in base_counters:
                                base_counters[base_number] = 0
                            
                            # Determine file number (each file contains 1 million entries)
                            file_number = (base_counters[base_number] // 1000000) + 1
                            
                            # Create a modified entry with only structures for this base
                            modified_entry = list(entry)
                            modified_entry[3] = structures
                            
                            # Determine output file path
                            output_file = os.path.join(output_dir, f"bases-{base_number}-{file_number}.txt")
                            
                            # Track new files created
                            if output_file not in base_files_created:
                                base_files_created.add(output_file)
                                print(f"  Created new file: {os.path.basename(output_file)}")
                            
                            # Append to the output file
                            with open(output_file, 'a') as out:
                                out.write(str(modified_entry) + '\n')
                            
                            # Increment counter for this base
                            base_counters[base_number] += 1
                            
                            total_entries += 1
                    
                    # Progress indicator for large files (every 100,000 entries)
                    if line_num % 100000 == 0:
                        print(f"  Processed {line_num} lines in current file...")
                
                except (SyntaxError, ValueError) as e:
                    print(f"  Error parsing line {line_num} in {filename}: {e}")
                except Exception as e:
                    print(f"  Error processing line {line_num} in {filename}: {e}")
    
    print(f"\nProcessing complete!")
    print(f"Total entries processed: {total_entries}")
    print(f"Created/updated {len(base_files_created)} base files")
    
    # Print statistics for the bases with the most entries
    print("\nBases with the most entries:")
    top_bases = sorted(base_counters.items(), key=lambda x: x[1], reverse=True)[:10]
    for base, count in top_bases:
        file_count = (count // 1000000) + 1
        print(f"  Base {base}: {count} entries ({file_count} files)")

def main():
    if len(sys.argv) != 3:
        print("Usage: python organize_by_base.py <input_directory> <output_directory>")
        sys.exit(1)
    
    input_dir = sys.argv[1]
    output_dir = sys.argv[2]
    
    if not os.path.isdir(input_dir):
        print(f"Error: Input directory '{input_dir}' does not exist")
        sys.exit(1)
    
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    
    process_files(input_dir, output_dir)

if __name__ == "__main__":
    main()
