#!/usr/bin/python
#The Python "sys" module provides access to command-line (sys.argv) and exists the program if there is an error.
#The Python "re" module provides regular expression support.

import sys
import re

# Parse command-line arguments
args = sys.argv

try:
    input_file = args[args.index('--input') + 1]
    output_file = args[args.index('--output') + 1]
    operation = args[args.index('--operation') + 1]
except Exception as e:
    print ("Error: ", e)
    sys.exit(1)


#------------------------------------------------------------------------------------------------------
# ANALYSIS I/O and SUMMARY
#------------------------------------------------------------------------------------------------------

## Function: check format

def check_format(input_file, output_file):
    '''
        The function checks that input and output files are either FASTA and FASTQ files
        and ensure they have the same format.

        Args:
             - input_file(str)
             - output_file (str)

        Returns: fmt: "fasta" or "fastq" depending on the detected format

        Raises: Error if files are not FASTA/FASTQ or formats don't match
    '''
        
    #Use regex to confirm valid I/O file extensions (.fasta or .fastq, case-insensitive)
    match_input = re.search(r'\.fasta$|\.fastq$', input_file, re.IGNORECASE)
    match_output = re.search(r'\.fasta$|\.fastq$', output_file, re.IGNORECASE)

    #Validate both files are acceptable formats
    if not match_input or not match_output:
        print("Error: Both input and output must be .fasta or .fastq files.")
        sys.exit(1)

    #Ensure input and output share the same format
    if match_input.group() != match_output.group():
        print("Error: Input and output files must be in the same format.")
        sys.exit(1)

    #Determine the file format
    fmt= "fasta" if match_input.group(0).lower().endswith("fasta") else "fastq"
    
    return fmt

## Function: output check

def output_check(output_file):
    '''
    The function checks if the output file can be created or overwritten.

    Args:
         - output_file (str): path to output file

    Raises:
         Exits the program if file cannot be opened for writing.
    '''
    try:
        # Try opening the file in write-text mode
        with open(output_file, "wt") as output:
            pass            #Just test if the file can be opened for writing
    except Exception as e:
        # If an error occurs (e.g., missing permissions, invalid path, etc.),
        # print the error message and exit the program with status code 1.
        print("Error: ", e )
        sys.exit(1)


## Function: read

def read(input_file,fmt):
    '''
    The function reads a FASTA or FASTQ file and store all sequences in a list of tuple

    Args:
         - input_file
         - fmt:detected file format, either  fasta or fastq
         
    Returns: a list of tuples representing the sequences.    
    
    '''
    
    sequences = []  # List to store all parsed sequences

    

    # Open the input_file in text mode for reading
    try:
        with open(input_file, "rt") as f:

            ## FASTA file parsing
            if fmt == "fasta":
                header, seq = None, []  # Temporary storage for header and sequence lines

                for line in f:
                    line = line.strip()
                    # Header of FASTA starts with ">"
                    if line.startswith(">"):
                        # If we have already a previous header, save the previous one
                        if header is not None:
                            sequences.append((header, ''.join(seq)))
                        header = line
                        seq = []    # Reset sequence for new entry
                    else:
                        seq.append(line)
                 # Append the last read sequence
                if header is not None:
                    sequences.append((header, ''.join(seq)))
                        

                ## FASTQ file parsing:
            elif fmt == "fastq":
                lines = [line.strip() for line in f if line.strip()]        # Read all non empty lines
                for i in range(0, len(lines), 4):  # Read blocks of 4 lines for each read
                    header = lines[i].strip()
                    seq = lines[i + 1].strip()
                    plus = lines[i + 2].strip()
                    qual = lines[i + 3].strip()
                    sequences.append((header, seq, plus, qual))
              

        return sequences
    except Exception as e:
        print("Error: ", e)
        sys.exit(1)



## Function: count_bases

def count_bases(seq, counter_dict):
    '''
    Updates a nucleotide count dictionary with the bases found in the sequence. For each bases in the sequence,
    if it matches one of the keys ('A','T','G','C','N') increments the count.

    Args:
         - seq (str): DNA sequence (string of bases such as A,T,G,C,N)
         - counter_dict: dictionary that keeps count of each bases

    Return: nothing because it updates the dictionary in place
    
    '''
    for b in seq.upper():           # Converts sequence to uppercase and iterates through each base
        if b in counter_dict:
            counter_dict[b] += 1
        else:
            counter_dict['N'] += 1   # Count any unknown base as 'N'



## Fuction: summary_report
            
def summary_report (total_reads, total_bases, perc_dict, adaptor_removed=None, trimmed_bases=None, perc_trimmed=None):
    '''
    Prints a detailed summary of processing results.

    Args:
         - total_reads (int): number of reads processed
         - total_bases (int): total number of bases
         - perc_dict (dict): dictionary with percentage for each base
         - adaptor_removed (int, optional): gives additional info on the number of adaptor found and removed
         - trimmed_bases (dict, optional): dictionary of bases trimmed
         - perc_trimmed (dict, optional): percentage composition of trimmed bases
    '''

    # Convert base percentage into strings
    perc_list = []
    for b in perc_dict:
        perc_list.append("%.1f%% %s" % (perc_dict[b], b))
    perc_str = ", ".join(perc_list)
    
    # Print total reads and bases processed 
    print ("Summary: ")
    print ("%d reads processed" % total_reads)
    print ("%d bases processed (%s)" % (total_bases, perc_str))

    #If trimming is performed, print bases trimmed and percentage
    if trimmed_bases and perc_trimmed:
        perc_trim_list =[]
        for b in perc_trimmed:
            perc_trim_list.append("%.1f%% %s" % (perc_trimmed[b], b))
        perc_trim_str = ", ".join(perc_trim_list)
        total_trimmed = sum(trimmed_bases.values())
        print("%d bases trimmed (%s)" % (total_trimmed, perc_trim_str))
        
    # If adaptor removal is performed, print number of adaptors found       
    if adaptor_removed is not None:
        print("%d adaptors found" % adaptor_removed)
    

    

#------------------------------------------------------------------------------------------------------------
# OPERATION FUNTIONS
#------------------------------------------------------------------------------------------------------------

##Function: reverse complement
                         
def reverse_complement(sequences, output_file):
    '''
    The function converts all the sequences in FASTA or FASTQ file into their reverse-complement counterpart.
    It determines wheter the input sequences are in FASTA or FASTQ format based on tuple lenght.

    For each sequence:
    - compute its reverse complement using  a predefined base-pairing dictionary;
    - writes the results to the output file, presevering the original format
    - tracks base composition statistics for summary output.

    Args:
         - sequences (list): a list of tuples representing sequences read from FASTA (header, seq) or
                             FASTQ (header, seq, plus, qual)
         - output_file (str): the output file were the reverse-complement sequences are written

    Result: Output file stores contains the reverse-complement sequence and a summary statistics is printed
            on the terminal.

    '''

    # Check if the output file is writable
    output_check(output_file)

    # Dictionary mapping each base to its complement
    complement_dict = {"A": "T", "G": "C", "T": "A", "C": "G", "N": "N"}
    # Initialize counters for base composition
    base_count = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
    # Counter for the total number of processed reads
    total_reads = 0

    #Open the output file for writing
    with open(output_file, "wt") as output:
        for s in sequences:
            # FASTA has two elements: header and seq
            if len(s) == 2:  # FASTA
                header, seq = s
                total_reads += 1
                count_bases(seq, base_count)

                # Apply the reverse complement by:
                # - replacing each base with its complement
                # - reversing the resulting string
                rev_comp = "".join(complement_dict.get(b, b) for b in seq)[::-1]

                # Write to output in FASTA format
                output.write(header + "\n" + rev_comp + "\n")

            # FASTQ has four elements: header, sequence, plus and quality
            elif len(s) == 4:  
                header, seq, plus, qual = s
                total_reads += 1
                count_bases(seq, base_count)

                # Reverse-complement each sequence and reverse the corresponding quality string
                rev_comp = "".join(complement_dict.get(b, b) for b in seq)[::-1]
                rev_qual = qual[::-1]

                #Write to output in FASTQ format
                output.write(header + "\n" + rev_comp + "\n" + plus + "\n" + rev_qual + "\n")
    
    #After processing all reads, calculate the total and percentage composition 
    total_bases = sum(base_count.values())
    if total_bases:
        perc = {b: (base_count[b] / total_bases) * 100 for b in base_count}

        #Print a summary report
        print ("File '%s' was successfully reversed-complemented ('%s')" % (input_file,output_file))
        summary_report(total_reads, total_bases, perc)
        


## Function: Trim

def trim(sequences, output_file, trim_left=0, trim_right=0):
    '''
    Trim sequences from the left and right ends and write results to an output file. It handles both FASTA
    and FASTQ formats.

    Args:
         - sequences (list): a list of tuples representing sequences read from FASTA (header, seq) or
                             FASTQ (header, seq, plus, qual)
         - output_file (str): the output file were the trimmed sequences are written
         - trim_left (int): number of bases to trim from the start of each sequence (user-defined)
         - trim_right (int): number of bases to trim from the end of each sequence (user-defined)

    Result: Output file stores trimmed sequences. Computes base composition before and after trimming.
            Updates quality strings in FASTQ to match trimmed sequences. Prints a summary on the terminal 
    '''

    
    # Check if the output file is writable
    output_check(output_file)
    
    # Initialize dictionaries to count bases before and after trimming
    base_counts = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'N': 0}
    trimmed_bases = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'N': 0}
    # Counter for total number of reads
    total_reads = 0
    
    # Open output file for writing trimmed sequences
    with open(output_file, "wt") as output:
        for s in sequences:
            # Trimming of FASTA 
            if len(s) == 2:  
                header, seq = s
                total_reads += 1

                # Counts bases before trimming
                count_bases(seq, base_counts)

                # Slice sequence to remove user-specified number of bases from left and righ
                trimmed_seq = seq[trim_left:len(seq) - trim_right if trim_right else None]
                # Count bases after trimming
                count_bases(trimmed_seq, trimmed_bases)
                
                # Write trimmed sequence to output in FASTA format
                output.write(header + "\n" + trimmed_seq + "\n")

            # Trimming of FASTQ
            elif len(s) == 4:  # FASTQ
                header, seq, plus, qual = s
                total_reads += 1

                # Counts bases before trimming
                count_bases(seq, base_counts)

                # Trim sequence and quality string to maintain alignment
                trimmed_seq = seq[trim_left:len(seq) - trim_right if trim_right else None]
                trimmed_qual = qual[trim_left:len(qual) - trim_right if trim_right else None]
                # Count bases after trimming
                count_bases(trimmed_seq, trimmed_bases)

                # Write trimmed sequence to output in FASTQ format
                output.write(header + "\n" + trimmed_seq + "\n" + plus + "\n" + trimmed_qual + "\n")

    # Calculate total bases before trimming 
    total_bases = sum(base_counts.values())
    if total_bases:
        # Percentage composition before and after trimming 
        perc_before = {b: (base_counts[b] / total_bases) * 100 for b in base_counts}
        perc_after = {b: (trimmed_bases[b] / sum(trimmed_bases.values())) * 100 for b in trimmed_bases}

        # Print a summary report
        print("File '%s' was successfully hard-trimmed ('%s')" % (input_file, output_file))
        summary_report(total_reads, total_bases, perc_before, trimmed_bases=trimmed_bases, perc_trimmed=perc_after)
       


## Function adaptor removal
        
def adapt(sequences, output_file, adaptor_seq):
    '''
    Searches a user-specified adaptor sequence from the beginning of each sequence. If the adaptor is found,
    it is trimmed from the left. For the FASTQ files, the corresponding quality string is trimmed accordingly.

    Args:
         - sequences (list): list of tuples representing sequences (FASTA or FASTQ)
         - output-file str): he output file where the  sequences are written after adaptor removal
         - adaptor_seq (str): the adaptor removal specified by user to remove from the start of the reads

    Results: Checks each sequence for the adaptor at the beginning; trims the adaptor if present and update
             the quality strings. Counts total reads processed, bases and number of adaptor removed. At the end
             produces a summary report.      

    '''
    
    # Check if the output file is writable
    output_check(output_file)
    
    ## Initialize base count dictionary and counters
    base_counts = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'N': 0}
    total_reads = 0
    adaptors_removed = 0

    # Open output file for writing processed reads
    with open(output_file, "wt") as output:
        for s in sequences:
            # FASTA processing 
            if len(s) == 2:  # FASTA
                header, seq = s
                total_reads += 1

                # Counts bases before trimming
                count_bases(seq, base_counts)
                # Removes adaptor if sequence starts with it
                if seq.startswith(adaptor_seq):
                    seq = seq[len(adaptor_seq):]
                    adaptors_removed += 1

                # Write sequence to output in FASTA format
                output.write(header + "\n" + seq + "\n")

            # FASTQ processing 
            elif len(s) == 4:  # FASTQ
                header, seq, plus, qual = s
                total_reads += 1

                # Counts bases before trimming 
                count_bases(seq, base_counts)
                
                # Remove adaptor and adjust quality string
                if seq.startswith(adaptor_seq):
                    seq = seq[len(adaptor_seq):]
                    qual = qual[len(adaptor_seq):]
                    adaptors_removed += 1

                # Write sequence to output in FASTQ format
                output.write(header + "\n" + seq + "\n" + plus + "\n" + qual + "\n")
                
    #Calculate total number of bases and percentage 
    total_bases = sum(base_counts.values())
    if total_bases:
        perc = {b: (base_counts[b] / total_bases) * 100 for b in base_counts}

        # Print a summary report
        print("File '%s' was successfully processed ('%s')" % (input_file, output_file))
        summary_report(total_reads, total_bases, perc, adaptor_removed=adaptors_removed)

#----------------------------------------------------------------------------------------------
# Main dispatcher
#----------------------------------------------------------------------------------------------
# Read all sequences from input file (FASTA or FASTQ, depending on format)
fmt = check_format (input_file, output_file)
sequences = read(input_file,fmt)


# Selection of the operation requested by user via command-line
if operation == "rc":
    # Perform reverse complement on all sequences
    reverse_complement(sequences, output_file)

elif operation == "trim":
    try:
        # Get number of bases to trim from left and right (default 0 if not specified)
        trim_left = int(args[args.index('--trim-left') + 1]) if "--trim-left" in args else 0
        trim_right = int(args[args.index('--trim-right') + 1]) if "--trim-right" in args else 0
        # Perform trimming operation with specified values
        trim(sequences, output_file, trim_left, trim_right)
    except Exception as e:
            print("Error: ", e)
            sys.exit(1)

elif operation == "adaptor-removal":
    # Ensure adaptor removal is provided
    if "--adaptor" not in args:
        print("Missing adaptor sequence argument (--adaptor).")
        sys.exit(1)

    # Get adaptor and convert to uppercase for consistency
    adaptor_seq = args[args.index("--adaptor") + 1].upper()

    # Validate adaptor contains only A/T/G/C/N
    valid_dna = {"A", "T", "G", "C", "N"}
    if not all(base in valid_dna for base in adaptor_seq):
        print("Adaptor sequence contains invalid characters. Use only A, T, G, C, or N.")
        sys.exit(1)
    #Perform adapator removal
    adapt(sequences, output_file, adaptor_seq)

else:
    # Invalid or unsupported operation
    print(f"Invalid operation '{operation}'. Choose from: rc, trim, adaptor-removal")
    sys.exit(1)
