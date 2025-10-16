#!/bin/bash
#SBATCH --job-name=Seurat_Umap_Pal2021
#SBATCH --output=seurat_output_%j.txt
#SBATCH --error=seurat_error_%j.txt
#SBATCH --account=def-kuzminel
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G

module load r/4.4.0


for min_umi in 2000 3000 10000; do
    mkdir -p ../Outputs/June_27/$min_umi/Seurat_Results/Bassez/
    mkdir -p ../Outputs/June_27/$min_umi/Seurat_Results/Wu/
    mkdir -p ../Outputs/June_27/$min_umi/Seurat_Results/Pal/
    mkdir -p ../Outputs/June_27/$min_umi/Seurat_Results/Healthy/
    mkdir -p ../Outputs/June_27/$min_umi/Seurat_Results/Gao/


    # datasets=(
    #     "../Data/Breast/Data_Gao2021_Breast/Breast/ Gao2021 ../Outputs/June_24/1000/Seurat_Results/Gao/"
    #     "../Data/Breast/Data_Pal2021_Breast/Group5/ Pal2021 ../Outputs/June_24/1000/Seurat_Results/Pal/"
    #     "../Data/Breast/Data_Pal2021_Breast/Group1/ HealthyPal2021 ../Outputs/June_24/1000/Seurat_Results/Healthy/"
    # )


    # datasets=(
    #     "../Data/Breast/Data_Gao2021_Breast/Breast/ Gao2021 ../Outputs/June_27/$min_umi/Seurat_Results/Gao/ $min_umi"
    #     "../Data/Breast/Data_Pal2021_Breast/Group5/ Pal2021 ../Outputs/June_27/$min_umi/Seurat_Results/Pal/ $min_umi"
    #     "../Data/Breast/Data_Pal2021_Breast/Group1/ HealthyPal2021 ../Outputs/June_27/$min_umi/Seurat_Results/Healthy/ $min_umi"
    #     "../Data/Breast/Data_Bassez2021_Breast/ Bassez2021 ../Outputs/June_27/$min_umi/Seurat_Results/Bassez/ $min_umi"
    #     "../Data/Breast/Data_Wu2021_Breast/ Wu2021 ../Outputs/June_27/$min_umi/Seurat_Results/Wu/ $min_umi"
    # )

    datasets=(
        "../Data/Breast/Data_Bassez2021_Breast/ Bassez2021 ../Outputs/June_27/$min_umi/Seurat_Results/Bassez/ $min_umi"
    )

    for dataset in "${datasets[@]}"; do
        set -- $dataset

        path=$1
        Name=$2
        res=$3
        min_umi=$4
        echo "min_umi: $min_umi"
        echo "Processing dataset: $Name"
        
        Rscript Seurat_Umap_Cancer.R "$path" "$Name" "$res" "$min_umi"

    done
done