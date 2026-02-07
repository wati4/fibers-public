"""
Python script to organize output data by Hodge numbers.

Takes as arguments input directory with files vxx-yy-aut.txt, output directory

Polytopes are organized by Hodge number in directories/files /h11/h21/Hodge-h11-h21.txt; within each file, polytopes are ordered by xx (number of vertices), yy (file index)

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
    """Process all input files and organize by Hodge numbers."""
    # Get sorted input files
    input_files = get_sorted_input_files(input_dir)
    
    # Track statistics
    total_entries = 0
    hodge_files_created = set()
    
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
                    
                    # Extract Hodge numbers from entry[1]
                    if len(entry) >= 2 and isinstance(entry[1], list):
                        hodge_pair = entry[1]
                        
                        # Make sure it's a valid pair of numbers
                        if len(hodge_pair) == 2 and all(isinstance(x, int) for x in hodge_pair):
                            x, y = hodge_pair
                        else:
                            print(f"  Warning: Invalid Hodge pair format at line {line_num}: {hodge_pair}")
                            continue
                    else:
                        print(f"  Warning: Cannot find Hodge numbers in entry at line {line_num}")
                        continue
                    
                    # Create directory structure if it doesn't exist
                    x_dir = os.path.join(output_dir, str(x))
                    if not os.path.exists(x_dir):
                        os.makedirs(x_dir)
                    
                    y_dir = os.path.join(x_dir, str(y))
                    if not os.path.exists(y_dir):
                        os.makedirs(y_dir)
                    
                    # Determine output file path
                    output_file = os.path.join(y_dir, f"Hodge-{x}-{y}.txt")
                    
                    # Track new files created
                    if output_file not in hodge_files_created:
                        hodge_files_created.add(output_file)
                    
                    # Append to the output file
                    with open(output_file, 'a') as out:
                        out.write(line + '\n')
                    
                    total_entries += 1
                    
                    # Progress indicator for large files (every 100,000 entries)
                    if total_entries % 100000 == 0:
                        print(f"  Processed {total_entries} entries so far...")
                
                except (SyntaxError, ValueError) as e:
                    print(f"  Error parsing line {line_num} in {filename}: {e}")
                except Exception as e:
                    print(f"  Error processing line {line_num} in {filename}: {e}")
    
    print(f"\nProcessing complete!")
    print(f"Total entries processed: {total_entries}")
    print(f"Created/updated {len(hodge_files_created)} Hodge number files")

def main():
    if len(sys.argv) != 3:
        print("Usage: python Hodge.py <input_directory> <output_directory>")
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
