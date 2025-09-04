NUM_WORKERS=20
EXPERIMENT=arvind_scell_mouse_051625_seuratObj.counts.15k-cells.4k-hvg

# single-cell data should be in .loom format (see notebooks for more info)
export F_LOOM="output/${EXPERIMENT}.loom"

# External data should be downloaded a priori
export F_TFS="external/tf_lists/allTFs_mm.txt"
export F_MOTIF="external/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"
export F_DB="external/cistarget/mm10"

# Also, download Docker container to run pyscenic
docker pull aertslab/pyscenic:0.12.1

# Databases for pyscenic ctx
export F_DBs="$F_DB/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather $F_DB/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather $F_DB/mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather $F_DB/mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather"

# Adjancencies (pyscenic grn)
OUTDIR="output/${EXPERIMENT}"
mkdir -p $OUTDIR
export F_ADJ="$OUTDIR/adj.csv"
# Regulons (pyscenic ctx)
export F_REG="$OUTDIR/reg.csv"
# Output, loom with aucell
export F_OUT="$OUTDIR/pyscenic.loom"



# temp dir on fast local disk (created on host; bind-mounted into container)
mkdir -p output/dask_tmp

clear && echo -e "\nRunning adjancencies\n"

docker run --rm -it \
        -u $(id -u):$(id -g) \
        -v "$PWD":"$PWD" \
        -w "$PWD" \
        --shm-size 16g \
        -e OMP_NUM_THREADS=1 \
        -e MKL_NUM_THREADS=1 \
        -e NUMEXPR_NUM_THREADS=1 \
        -e DASK_TEMPORARY_DIRECTORY="$PWD/output/dask_tmp" \
        aertslab/pyscenic:0.12.1 \
        pyscenic grn "$F_LOOM" "$F_TFS" -o "$F_ADJ" \
        --method genie3 \
        --num_workers $NUM_WORKERS

clear && echo -e "\nRunning regulons\n"

docker run --rm -it \
        -u $(id -u):$(id -g) \
        -v "$PWD":"$PWD" \
        -w "$PWD" \
        --shm-size 16g \
        -e OMP_NUM_THREADS=1 \
        -e MKL_NUM_THREADS=1 \
        -e NUMEXPR_NUM_THREADS=1 \
        -e DASK_TEMPORARY_DIRECTORY="$PWD/output/dask_tmp" \
                aertslab/pyscenic:0.12.1 \
                pyscenic ctx "$F_ADJ" \
                        $F_DBs \
                        --annotations_fname "$F_MOTIF" \
                        --expression_mtx_fname "$F_LOOM" \
                        --output "$F_REG" \
                        --mask_dropouts \
                        --num_workers $NUM_WORKERS

clear && echo -e "\nRunning aucell\n"

docker run --rm -it \
        -u $(id -u):$(id -g) \
        -v "$PWD":"$PWD" \
        -w "$PWD" \
        --shm-size 16g \
        -e OMP_NUM_THREADS=1 \
        -e MKL_NUM_THREADS=1 \
        -e NUMEXPR_NUM_THREADS=1 \
        -e DASK_TEMPORARY_DIRECTORY="$PWD/output/dask_tmp" \
                aertslab/pyscenic:0.12.1 \
                pyscenic aucell "$F_LOOM" \
                        "$F_REG" \
                        --output "$F_OUT" \
                        --num_workers $NUM_WORKERS

clear && echo -e "\nDONE!\n"
