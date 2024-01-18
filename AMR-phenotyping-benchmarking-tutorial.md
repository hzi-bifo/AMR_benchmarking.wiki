Our [AMR phenotyping benchmarking workflow](https://github.com/hzi-bifo/AMR_benchmarking) is a collection of benchmarking datasets with predefined partitioning, adapted AMR phenotyping methods, each assigned with nested cross-validation or its derivatives evaluation approaches depending on the software's intrinsic design, a set of metrics, and summary tables and visualizations generation procedures. 

In this tutorial, we provide a step-by-step fundamental guide for using our workflow to evaluate a model currently out of our benchmarking choice or a potential model that could be released in the feature by any third party. Two types of machine-learning (ML)-based AMR phenotyping methods are provided as examples. The first type is evaluated via nested cross-validations and the second type does not necessitate hyperparameter cross-validations, thus is evaluated via an iterative evaluation approach.

- [1. Configure file](#config)
- [2. Setup](#setup)
  - [2.1 Dependencies](#Dependencies)
  - [2.2 Installation](#Installation)
  - [2.3 Download genome sequences](#data)
- [3. ML-based methods evaluation](#evaluation1)
  - [3.1 Input](#Input1)
  - [3.2 Feature building](#feature)
  - [3.3 Nested cross-validation](#nCV)
  - [3.4 Run the workflow](#run1)
  - [3.5 Outputs](#outputs)
- [4. Rule-based methods evaluation](#evaluation2)
  - [4.1 Input](#Input2)
  - [4.2 AMR reports generation](#report)
  - [4.3 Iterative evaluation](#iter)
  - [4.4 Run the workflow and outputs](#outputs)



## <a name="config"></a>1. Configure file
Set the configure file `Config.yaml` in the root folder. You need to set the following options for evaluating your .

| option | action | values ([default])|
| ------------- | ------------- |------------- |
|dataset_location| To where the PATRIC dataset will be downloaded. ~246G| /vol/projects/BIFO/patric_genome|
|output_path| To where to generate the `Results` folder for the direct results of each software and further visualization. | ./|
|log_path| To where to generate the `log` folder for the intermediate files (~10 TB, while regularly cleaning files related to completed benchmarking species). | ./|
|n_jobs| CPU cores (>1) to use. | 10 |
|amr_env_name |conda env for general use |amr_env|


- Create a bash script
- 
```
function parse_yaml {
   local prefix=$2
   local s='[[:space:]]*' w='[a-zA-Z0-9_]*' fs=$(echo @|tr @ '\034')
   sed -ne "s|^\($s\):|\1|" \
        -e "s|^\($s\)\($w\)$s:$s[\"']\(.*\)[\"']$s\$|\1$fs\2$fs\3|p" \
        -e "s|^\($s\)\($w\)$s:$s\(.*\)$s\$|\1$fs\2$fs\3|p"  $1 |
   awk -F$fs '{
      indent = length($1)/2;
      vname[indent] = $2;
      for (i in vname) {if (i > indent) {delete vname[i]}}
      if (length($3) > 0) {
         vn=""; for (i=0; i<indent; i++) {vn=(vn)(vname[i])("_")}
         printf("%s%s%s=\"%s\"\n", "'$prefix'",vn, $2, $3);
      }
   }'
}
eval $(parse_yaml Config.yaml)

export PATH="$PWD"/src:$PATH
export PYTHONPATH=$PWD
SCRIPT=$(realpath "$0")
SCRIPTPATH=$(dirname "$SCRIPT")
```

## <a name="setup"></a>1. Setup
### <a name="Dependencies"></a>1.1 Dependencies
  -    Linux OS and `conda`. Miniconda2 4.8.4 was used by us
### <a name="Installation"></a>1.2 Installation
  - Create two conda environments, named amr_env and resfiner_env
  - Install packages with conda  
  ```
  conda env create -n  amr_env  -f ./install/amr_env.yml python=3.7
  ```
### <a name="data"></a>1.3 Download genome sequences
```
bash ./scripts/data_preprocess/retrieve_PATRIC_data.sh ${dataset_location}
```

## <a name="evaluation1"></a>2. ML-based methods evaluation
  
An example of evaluating the ML-based method that could 1) use the scikit-learn module for training classifiers, 2) the feature matrix could be built without phenotype information. Among our benchmarked methods, Seq2Geno2Pheno falls into this category.

### <a name="Input1"></a>2.1 Input
Specify the  Config.yaml

```

```

### <a name="feature"></a>2.2 Feature building


### <a name="feature"></a>2.2 Feature building


### <a name="run1"></a>2.4 Run the workflow

(1). <a href="https://github.com/hzi-bifo/AMR_benchmarking/blob/main/AMR_software/Pseudo/benchmarking.py"> Integrate the ML model to the evaluation framework based on instructions </a>  
(2). Run the <a href="https://github.com/hzi-bifo/AMR_benchmarking/blob/main/AMR_software/Pseudo/evaluate.py"> evaluation python scripts</a> 

```
usage: evaluate.py [-h] -software SOFTWARE_NAME -sequence PATH_SEQUENCE [-temp TEMP_PATH] [-l LEVEL] [-f_all] [-f_phylotree] [-f_kma] [-s SPECIES [SPECIES ...]] [-f_ml] [-cv CV_NUMBER]
                   [-n_jobs N_JOBS]

options:
  -h, --help            show this help message and exit
  -software SOFTWARE_NAME, --software_name SOFTWARE_NAME
                        software_name
  -sequence PATH_SEQUENCE, --path_sequence PATH_SEQUENCE
                        Path of the directory with PATRIC sequences
  -temp TEMP_PATH, --temp_path TEMP_PATH
                        Directory to store temporary files, like features.
  -l LEVEL, --level LEVEL
                        Quality control: strict or loose
  -f_all, --f_all       Benchmarking on all the possible species.
  -f_phylotree, --f_phylotree
                        phylogeny-aware evaluation
  -f_kma, --f_kma       homology-aware evaluation
  -s SPECIES [SPECIES ...], --species SPECIES [SPECIES ...]
                        species to run: e.g.'Pseudomonas aeruginosa' 'Klebsiella pneumoniae' 'Escherichia coli' 'Staphylococcus aureus' 'Mycobacterium tuberculosis' 'Salmonella enterica'
                        'Streptococcus pneumoniae' 'Neisseria gonorrhoeae'
  -f_ml, --f_ml         Perform neseted CV on ML models
  -cv CV_NUMBER, --cv_number CV_NUMBER
                        CV splits number. Default=10
  -n_jobs N_JOBS, --n_jobs N_JOBS
                        Number of jobs to run in parallel.

```
```
python AMR_software/Pseudo/evaluate.py -software 'seq2geno' -s 'Escherichia coli' -sequence '/vol/projects/patric_genome' -temp './' -f_phylotree -cv 10 -n_jobs 10
```

 
