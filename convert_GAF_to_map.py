# This script takes a GAF file with 2 columns with gene ID and GO ID as its 2nd and 4th columns.
# In the input, each line has only 1 gene ID associated with 1 GO ID.
# The output is a file with 1 gene ID column and all associated GO terms separated by a comma 
# and a space. This output file can be used by topGO in R for GO enrichment analysis.

from sys import argv

if len(argv) != 3:
	print("Run with 2 arguments: input_filename.gaf output_filename.map")
	exit(0)
else:
	pass
	
script, input_filename, output_filename = argv

current_file = open(input_filename)
write_page = open(output_filename, 'w')

# A dict will hold mappings of a gene ID string to all of its GO terms.
genes_and_GO = dict()

# Go through each line in original map file. If a gene ID is not in the
# dict as a key, add it to the dict. If it is, add the GO term to its values.
for line in current_file:
	current_line = line.split('\t')
	if len(current_line) == 1:
		continue
	gene_id = current_line[1]
	# This may need to be changed depending on the format of the GAF.
	GO_id = current_line[4]
	#print(GO_id)
	
	if gene_id not in genes_and_GO.keys():
		genes_and_GO[gene_id] = '\t' + GO_id
	else:
		genes_and_GO[gene_id] += ", " + GO_id
		
# Output the content of the dict to a txt file (extension .map).
for gene_id in genes_and_GO.keys():
	go_ids = genes_and_GO[gene_id]
	write_page.write(gene_id + go_ids + '\n')
	
write_page.close()
	