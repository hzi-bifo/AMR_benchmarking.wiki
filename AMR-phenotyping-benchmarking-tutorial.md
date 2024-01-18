
Our [AMR phenotyping benchmarking workflow](https://github.com/hzi-bifo/AMR_benchmarking) is a collection of benchmarking datasets with predefined partitioning, adapted AMR phenotyping methods, each assigned with nested cross-validation or its derivatives evaluation approaches depending on the software's intrinsic design, a set of metrics, and summary tables and visualizations generation procedures. 

In this tutorial, we provide a step-by-step fundamental guide for using our workflow to evaluate a model currently out of our benchmarking choice or that could be released in the feature by any third party. **Two types of machine-learning (ML)-based AMR phenotyping methods are provided as examples.**  
- The first is a classic ML model 1) that can use the [scikit-learn](https://scikit-learn.org/stable/supervised_learning.html#supervised-learning) module for training, 2) in which the feature matrix could be built without phenotype information, 3) encompasses several classifiers. Among our benchmarked methods, Seq2Geno2Pheno falls into this category. Those methods could be evaluated via nested cross-validations. 
- The second ML model does not necessitate hyperparameter cross-validations and encompasses several classifiers, thus is evaluated via an iterative evaluation approach.


## Table of Contents
- [1. Configure file](#config)
- [2. Setup](#setup)
  - [2.1 Dependencies](#Dependencies)
  - [2.2 Installation](#Installation)
  - [2.3 Download genome sequences](#data)
- [3.The first example: ML-based methods nested cross-validation](#evaluation1)
  - [3.1 Feature building](#feature)
  - [3.2 Nested cross-validation](#nCV)
  - [3.3 Run the workflow](#run1)
  - [3.4 Outputs](#outputs)
- [4. The second example: ML-based methods without nested cross-validation](#evaluation2)
  - [4.1 Iterative evaluation](#iter)
  - [4.2 Classifier selection](#classifier)
  - [4.3 Run the workflow and outputs](#outputs)



## <a name="config"></a>1. Configure file
- Set the configure file `Config.yaml` in the root folder. You only need to set the following general options.

| option | action | values ([default])|
| ------------- | ------------- |------------- |
|dataset_location| To where the PATRIC dataset will be downloaded. ~246G| /vol/projects/BIFO/patric_genome|
|output_path| To where to generate the `Results` folder for the direct results of each software and further visualization. | ./|
|log_path| To where to generate the `log` folder for the intermediate files (~10 TB, while regularly cleaning files related to completed benchmarking species). | ./|
|n_jobs| CPU cores (>1) to use. | 10 |
|amr_env_name |conda env for general use |amr_env|


## <a name="setup"></a>1. Setup
### <a name="Dependencies"></a>1.1 Dependencies
  -    Linux OS and conda. Miniconda2 4.8.4 was used by us
### <a name="Installation"></a>1.2 Installation

- Load the options set in `Config.yaml` in Linux shell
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

  - Create a conda environment, and install packages with conda in Linux shell
  ```
  conda env create -n ${amr_env_name}  -f ./install/amr_env.yml python=3.7 
  ```
### <a name="data"></a>1.3 Download genome sequences
- Download genome sequences via Linux shell
```
bash ./scripts/data_preprocess/retrieve_PATRIC_data.sh ${dataset_location}
```

## <a name="evaluation1"></a>2. ML-based methods evaluation
  - Create a folder under the `AMR_software` directory, preferably named as the software's name, e.g. `Pseudo` in this tutorial
  - Create two Python files, named `benchmarking.py` and `evaluate.py`
### <a name="feature"></a>2.2 Feature building





### <a name="feature"></a>2.2 Feature building


### <a name="run1"></a>2.4 Run the workflow
- 
```
import sys,os
sys.path.insert(0, os.getcwd())
import AMR_software.Pseudo.benchmarking as benchmarking
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('-software', '--software_name', type=str, required=True,
                    help='software_name')
parser.add_argument('-sequence', '--path_sequence', type=str, required=True,
                    help='Path of the directory with PATRIC sequences')
parser.add_argument('-temp', '--temp_path', default='./', type=str, required=False,
                    help='Directory to store temporary files, like features.')
parser.add_argument('-l', '--level', default='loose', type=str,
                    help='Quality control: strict or loose')
parser.add_argument('-f_all', '--f_all', dest='f_all', action='store_true',
                    help='Benchmarking on all the possible species.')
parser.add_argument('-f_phylotree', '--f_phylotree', dest='f_phylotree', action='store_true',
                    help='phylogeny-aware evaluation')
parser.add_argument('-f_kma', '--f_kma', dest='f_kma', action='store_true',
                    help='homology-aware evaluation')
parser.add_argument('-s', '--species', default=[], type=str, nargs='+', help='species to run: e.g.\'Pseudomonas aeruginosa\' \
            \'Klebsiella pneumoniae\' \'Escherichia coli\' \'Staphylococcus aureus\' \'Mycobacterium tuberculosis\' \'Salmonella enterica\' \
            \'Streptococcus pneumoniae\' \'Neisseria gonorrhoeae\'')
parser.add_argument('-f_ml', '--f_ml', dest='f_ml', action='store_true',
                    help='Perform neseted CV on ML models')
parser.add_argument("-cv", "--cv_number", default=10, type=int,
                    help='CV splits number. Default=10 ')
parser.add_argument('-n_jobs','--n_jobs', default=1, type=int, help='Number of jobs to run in parallel.')
parsedArgs = parser.parse_args()
parser.print_help()


### initiating
EVAL = benchmarking.SSSA(parsedArgs.software_name,parsedArgs.path_sequence,parsedArgs.temp_path,parsedArgs.s,
                         parsedArgs.f_all, parsedArgs.f_phylotree, parsedArgs.f_kma,parsedArgs.cv,parsedArgs.n_jobs)

#### 1. Feature building
EVAL.prepare_feature()


#### 2. nested CV
EVAL.ml()


```



- Linux shell
```
python AMR_software/Pseudo/evaluate.py -software 'seq2geno' -s 'Escherichia coli' -sequence '/vol/projects/patric_genome' -temp './' -f_phylotree -cv 10 -n_jobs 10
```


 
