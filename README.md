# dGPCRins
Designed GPCR responsive to insulin
1. Dock

   $ROSETTA/docking_protocol.linuxgccrelease \
    -database /storage/lupeilongLab/jinfei/rosetta/database \
    -s $PDB \
    -partners R_AB \
    -randomize1 \
    -docking:low_res_protocol_only \
    -mute core.util.prof \
    -out:overwrite \
    -out:file:scorefile ${SLURM_ARRAY_TASK_ID}.sc \
    -mute core.io.database \
    -no_filters \
    -out:path:all $OUTDIR \
    -nstruct 10
3. Filter the dock result

   python pack_array_filter.py
5. Select the top score from each pose

   python fibonacci.py
7. Label the interface of receptor pocket

   python pre_mpnn.py
9. Redesigned the interface residues

   cd $LigandMPNN
    python run.py \
      --pdb_path_multi "$PDB_FILE" \
      --redesigned_residues_multi "$JSON_FILE" \
      --out_folder "$OUTPUT_DIR" \
11. Generate json files for AF3 folding

    python fa2json_multi.py
13. AF3 folding

    singularity exec \
        --nv \
        --bind $INPUT_DIR:/root/af_input \
        --bind $OUTPUT_DIR:/root/af_output \
        --bind /data/af3_data/af3_models/:/root/models \
        --bind /data/af3_data/af3_data/:/root/public_databases \
        /data/af3_data/alphafold3-um-modify.sif \
    python /app/alphafold/run_alphafold.py \
        --json_path=/root/af_input/$BASENAME \
        --model_dir=/root/models \
        --db_dir=/root/public_databases \
        --output_dir=/root/af_output/ \
        --jax_compilation_cache_dir=/root/af_output/cache/
15. Analyze AF3 metrics

    python iptm.py
17. Inspect conformation

    python conformation.py
19. Inspect the binding modes

    python postprocess.py

# dGPCRins-ECD
Designed insulin binder as ECD
1. scaffold generation

   python /share/home/lupeilongLab/jinfei/RFdiffusion/scripts/run_inference.py \
  inference.input_pdb="$pdb" \
  inference.output_prefix="$outdir/${SLURM_ARRAY_TASK_ID}" \
  contigmap.contigs='[0/A1-21/0 0/B1-28/0 0/56-56/C1-12/0 0/R1-274/0]'
3. sequence design

   cd $LigandMPNN
   python run.py \
        --pdb_path "$PDB_FILE" \
        --redesigned_residues "A50 A51 A52 A53 A54 A55 A56 A57 A58 A59 A60 A61 A62 A63 A64 A65 A66 A67 A68 A69 A70 A71 A72 A73 A74 A75 A76 A77 A78 A79 A80 A81 A82 A83 A84 A85 A86 A87 A88 A89 A90 A91 A92 A93 A94 A95 A96 A97 A98 A99 A100 A101 A102 A103 A104 A105 A106 A107 A108 A109 A112 A113 "  \
        --out_folder "$OUTDIR" \
5. Generate json files for AF3 folding

   python fa2json_multi.py
7. Analyze AF3 metrics

   python ptm.py #for binder

   python iptm.py #for complex
9. Filter the binder seqs

   python seq_ag.py

   
