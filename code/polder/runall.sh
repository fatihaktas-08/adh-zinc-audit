SF="/mnt/user-data/uploads/The Protein Journal Revision/Submission Package/ESM_3/revision_work/density_validation"
job(){ name=$1; model=$2; sf=$3; sel=$4; mkdir -p $name; cd $name; timeout 1700 python3 ../runpolder.py ../$model $sf "solvent_exclusion_mask_selection=$sel" output_file_name_prefix=$name > log.txt 2>&1; echo EXIT $? >> log.txt; cd ..; }
job p41_OA 8G41.cif ../8g41.mtz "chain A and resname HOH and resseq 548"
job p41_OB 8G41.cif ../8g41.mtz "chain B and resname HOH and resseq 590"
job p39_CA 8G39.cif ../8g39.mtz "chain A and resname CXF"
job p39_CB 8G39.cif ../8g39.mtz "chain B and resname CXF"
job p41_ZnA 8G41.cif ../8g41.mtz "chain A and resseq 401 and element Zn"
job p41_ZnB 8G41.cif ../8g41.mtz "chain B and resseq 401 and element Zn"
job p39_ZnA 8G39.cif ../8g39.mtz "chain A and resseq 401 and element Zn"
job p39_ZnB 8G39.cif ../8g39.mtz "chain B and resseq 401 and element Zn"
echo ALLDONE > alldone.txt
