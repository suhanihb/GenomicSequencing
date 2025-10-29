# Takes a GFF file (specifically written for PlasmoDB-53_Pfalciparum3D7.gff)
# and returns the list of annotations in a .txt file.

# Note that between versions 48 and 53, the GFF format changed. This script
# had to be edited. The original, written for version 33, no longer works
# for the newest versions on PlasmoDB.

from sys import argv

if len(argv) != 3:
	print("Run with 2 arguments: input_filename.gff output_filename.txt")
	exit(0)
else:
	pass
	
script, input_filename, output_filename = argv

current_file = open(input_filename)
write_page = open(output_filename, 'w')

genes_and_annotations = dict()

for line in current_file:
	if '##' in line:
		continue;
	else:
		pass
	current_line = line.split('\t')
	if 'gene' not in current_line[2]:
		continue;
	else:
		pass
		
	id_info = current_line[8]
	with_gene_id = id_info.split(';')[0]
	gene_id = with_gene_id.split('=')[1]
	annotation = id_info.split('description=')[1].rstrip()
	genes_and_annotations[gene_id] = annotation
	
for gene_name in genes_and_annotations.keys():
	annotation = genes_and_annotations[gene_name]
	gene_string = f"{gene_name}" + '\t' + f"{annotation}"
	write_page.write(gene_string + '\n')
		
	
	
