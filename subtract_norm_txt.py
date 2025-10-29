# This script subtracts one norm.txt file from another. These files represent normalized by-nucleotide
# coverage from ChIP-seq. It then converts any negative values to 0 in the output. 
# This is most likely used to remove background from an experimental sample using a negative control sample.
# NOTE: Subtracts input_two from input_one.

from sys import argv

if len(argv) != 4:
	print("Run with 3 arguments: input_one_norm.txt input_two_norm.txt output_norm.txt")
	exit(0)
else:
	pass

script, input_one_filename, input_two_filename, output_filename = argv


write_page = open(output_filename, 'w')

chromosome_error_counter = 0
nucleotide_error_counter = 0

chromosome_ok = True

# Open up input files simultaneously and go through line-by-line,
# ensuring that chromosome and nucleotide numbers are the same between
# the files, and then adding the read counts for each nucleotide together
# and dividing by two.
with open(input_one_filename) as input_one, open(input_two_filename) as input_two:
	for line1, line2 in zip(input_one,input_two):
		current_line1 = line1.split('\t') 
		current_line2 = line2.split('\t')
		
		if (current_line1[0] == current_line2[0]):
			chromosome = current_line1[0]
			chromosome_ok = True
		else:
			chromosome_error_counter += 1
			chromosome_ok = False
			#print("ERROR: Chromosomes did not match between the input files.\n")
			#print(f"Chromosome from input file 1: {current_line1[0]}\n")
			#print(f"Chromosome from input file 2: {current_line2[0]}\n")
			
			
		if (current_line1[1] == current_line2[1]):
			nucleotide = int(current_line1[1])
			nucleotide_ok = True
		else:
			nucleotide_error_counter += 1
			nucleotide_ok = False
			#print("ERROR: Nucleotides did not match between the input files.")
			#print(f"Chromosome and nucleotide from input file 1: {current_line1[0]} {current_line1[1]}")
			#print(f"Chromosome and nucleotide from input file 2: {current_line2[0]} {current_line2[1]}")
			#exit(1)
			
		read_count_input_one = float(current_line1[2].rstrip())	
		read_count_input_two = float(current_line2[2].rstrip())
		
		# This is the only block that is different in the subtract_norm_txt.py script
		# as compared to the merge_norm_txt.py script.
		read_count = read_count_input_one - read_count_input_two
		if (read_count < 0):
			read_count = 0
		else:
			pass
		
		if chromosome_ok and nucleotide_ok:
			write_page.write(f"{chromosome}\t{nucleotide}\t{read_count}\n")
		else:
			pass
			
	print(f"Chromosome errors: {chromosome_error_counter}")	
	print(f"Nucleotide errors: {nucleotide_error_counter}")
	write_page.close()

