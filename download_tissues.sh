#!/usr/bin/env bash
# Download the four cross-tissue datasets (Tabula Muris Senis, 10x 3' v2) from CZ cellxgene.
# Used by notebook section 8 (cross-tissue specificity). All same assay -> no batch.
set -e
mkdir -p data/tissues
base="https://datasets.cellxgene.cziscience.com"
curl -L -o data/tissues/thymus.h5ad   "$base/3468c89a-2103-4e15-8413-3d21aa2f68df.h5ad"
curl -L -o data/tissues/liver.h5ad    "$base/7d2b585b-81bb-4520-a4ba-0eeeeee3bb8d.h5ad"
curl -L -o data/tissues/pancreas.h5ad "$base/b257ae76-c030-4d61-9a73-775b5d195a9a.h5ad"
curl -L -o data/tissues/kidney.h5ad   "$base/cfd31d35-ceb2-4990-b0b5-3434ecbb7967.h5ad"
echo "Done -> data/tissues/"
