# !/bin/bash
# windows

input_path="C:\Users\user\Downloads"
file_name="20240511_E_compare.xlsx"

method="pd"
protein_probability="0.01"
unique_peptides="2"
combined_total_peptides="2"
combined_unique_spectral_count="2"
imputation_threshold="0.6"
cv_threshold="0.3"
log_positive_constant="1e7"

input_path=$(echo "$input_path" | sed 's|\\|/|g' | sed 's|C:|/mnt/c|')

docker run --rm -v ${input_path}:/mnt/data semi_auto_bi_module -i /mnt/data --f ${file_name} -m ${method} -pp ${protein_probability} -up ${unique_peptides} -ctp ${combined_total_peptides} -cusc ${combined_unique_spectral_count} -imp ${imputation_threshold} -cv ${cv_threshold} -lpc ${log_positive_constant}