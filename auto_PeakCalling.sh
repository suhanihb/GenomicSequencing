samples=("Sample01_properlypaired" "Sample02_properlypaired" "Sample03_properlypaired" "Sample04_properlypaired")  # Adjust for your samples
controls=("Control01_properlypaired" "Control02_properlypaired" "Control03_properlypaired" "Control04_properlypaired")  # Corresponding controls
q_values=("0.05" "0.01" "0.001")  # q-values to check

for i in ${!samples[@]}; do
  for q in ${q_values[@]}; do
    macs3 callpeak -t ${samples[$i]}.bam -c ${controls[$i]}.bam -f BAMPE -g 18.5e6 -n macs/${samples[$i]}_q${q} -B -q $q
    echo "MACS3 done for ${samples[$i]} with q=$q"
  done
done
