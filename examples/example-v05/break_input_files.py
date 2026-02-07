# code written using Claude 

import sys
import os
import re

def split_polytope_file(input_file, max_polytopes_per_file, output_dir):
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # Get base filename without extension
    base_name = os.path.splitext(os.path.basename(input_file))[0]
    
    # Compile regex pattern to identify the start of a polytope
    pattern = re.compile(r'^\d+\s+\d+\s+M:.+N:.+H:.+\[\-?\d+\]')
    
    current_file_num = 1
    current_polytope_count = 0
    current_polytope_content = []
    current_output_file = os.path.join(output_dir, f"{base_name}-{current_file_num}.txt")
    output_file = open(current_output_file, 'w')
    
    # Process the file line by line
    with open(input_file, 'r') as f:
        for line in f:
            # Check if this line starts a new polytope
            if pattern.match(line):
                # If we've already collected a polytope, write it to the current output file
                if current_polytope_content:
                    output_file.write(''.join(current_polytope_content))
                    current_polytope_content = []
                    current_polytope_count += 1
                
                # If we've reached the max for this file, start a new one
                if current_polytope_count >= max_polytopes_per_file:
                    output_file.close()
                    print(f"Created {current_output_file} with {current_polytope_count} polytopes")
                    current_file_num += 1
                    current_polytope_count = 0
                    current_output_file = os.path.join(output_dir, f"{base_name}-{current_file_num}.txt")
                    output_file = open(current_output_file, 'w')
            
            # Collect this line for the current polytope
            current_polytope_content.append(line)
    
    # Write any remaining polytope content
    if current_polytope_content:
        output_file.write(''.join(current_polytope_content))
        current_polytope_count += 1
    
    output_file.close()
    print(f"Created {current_output_file} with {current_polytope_count} polytopes")

def main():
    if len(sys.argv) != 4:
        print("Usage: python break_input_files.py input_file max_polytopes_per_file output_directory")
        sys.exit(1)
    
    input_file = sys.argv[1]
    try:
        max_polytopes_per_file = int(sys.argv[2])
        if max_polytopes_per_file <= 0:
            raise ValueError
    except ValueError:
        print("Error: max_polytopes_per_file must be a positive integer")
        sys.exit(1)
    
    output_dir = sys.argv[3]
    
    split_polytope_file(input_file, max_polytopes_per_file, output_dir)

if __name__ == "__main__":

    main()
