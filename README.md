# TaxSeedo v0.0.4 (beta): An energy-saving tool for rapid classification of bacteria
## Dependencies (latest)
* python=3.9
* biopython
* blast=2.12.0 (for ANI)
* numpy
* pandas
* seaborn-base
* matplotlib-base
* orthoani
* r
* requests
* scikit-learn

## Install virtual environemnt/package manager
### Miniconda (good way to manage packages needed for Taxseedo) for Linux
```
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

### Miniconda for MacOSX
```
curl https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh
bash Miniconda3-latest-MacOSX-x86_64.sh
```

### Press ENTER to review the license agreement and type `yes` to agree to the license terms

### Confirm Miniconda3 to be installed in your user directory (`/home/user/miniconda3`) or specify a different location by providing the respective path:
```
/path/to/miniconda3
```

### When prompted if the installer should initialize Miniconda3 by running conda init - type `yes`

### After the installation, source the .bashrc, .bash_profile or .zshrc file located in your home directory (whichever applies)
```
source ~/.bashrc
```
### or
```
source ~/.bash_profile
```
### or 
```
source ~/.zshrc
```

### Create TaxSeedo environment (must be in the respective order to show priority) 
```
conda config --add channels bioconda
conda config --add channels conda-forge
conda create --name taxseedo python=3.9 biopython=1.79 blast seaborn-base r requests scikit-learn pip=21
pip install orthoani
```

### If you wish not to activate the base environment upon login in, execute the following code:
```
conda config --set auto_activate_base false
```

## Set up TaxSeedo
### Clone TaxSeedo from the online repository
```
git clone https://ryanjameskennedy@bitbucket.org/ryanjameskennedy/TaxSeedo.git
```

### Activate the taxseedo environment
```
conda activate taxseedo
```

### Install TaxSeedo
```
cd path/to/TaxSeedo
pip install .
```

### Download TaxSeedo's database (~3Gb)
```
wget -r -np -nH --cut-dirs 1 --reject "index.html*" https://share.scelse.ntu.edu.sg/files/TaxSeedoDB
```

### Add the following code to your ~/.bash_profile, ~/.bashrc or ~/.zshrc file:
```
export TAXSEEDODB_DATA_PATH=/path/to/TaxSeedoDB
```

### Source the .bashrc or .bash_profile file located in your home directory
```
source ~/.bashrc
```
### or
```
source ~/.bash_profile
```
### or 
```
source ~/.zshrc
```

## Using TaxSeedo
### Use the help argument for information regarding the TaxSeedo's methods
```
taxseedo -h
```

### Use the method help argument for information regarding the input for each of TaxSeedo's methods (`classify`, `ani`, `merge` and `visualise`)
```
taxseedo <method> -h
```

### Classify genomic/metagenomic data
```
taxseedo classify [--metagenomic] [--contig] [-fa/-fq] [-st/-sp/-g] [-b/-f/-c] -i <Input_File> [<Input_File2>] -o <Output_Filepath>
```

### TaxSeedo classification flags
| Flag type            | Argument type      | Required | Default       | Alternative(s)             |
| -------------------- | ------------------ | -------- | ------------- | -------------------------- |
| Input file format    | Mutually exclusive | False    | -fa/--fasta   | -fq/--fastq                |
| Taxonomic rank       | Mutually exclusive | False    | -sp/--species | -g/--genus; -st/--strain   |
| Kingdom/superkingdom | Mutually exclusive | False    | -b/--bacteria | -f/--fungi; --all_kingdoms |
| Metagenomic analysis | Optional           | False    | --metagenomic | NA                         |
| Contig analysis      | Optional           | False    | --contig      | NA                         |

## Example workflow
### Classify assembled genome on species-level using bacterial database (default)
```
taxseedo classify -i genome.fasta -o taxseedo_results_out.csv
```

### In order to continue with the visualisation of the distance between the query and it's closest relatives, download the ~4 genomes from [NCBI's genome browser](https://www.ncbi.nlm.nih.gov/genome/browse#!/overview/) that correspond to the top hit in the TaxSeedo results. Furthermore, download ~3 genomes that are from the same genus as your top hit and ~2 genomes that are from a different genus, and place them all in the same directory (i.e. `genome_dir`).

### Perform pairwise matrix ANI on selected genomes (from previous step)
```
ls genome_dir/ > genome_list.txt
taxseedo ani -ql genome_list.txt -rl genome_list.txt --output_dir results_dir/
```

### Clone [ggdc-robot.py] for dDDH query submission
```
git clone https://github.com/andrewfrank/ggdc-robot.git
```

### Perform pairwise matrix dDDH on selected genomes and save `ggdc_results_*.csv` files from your email to the `results_dir`
```
path/to/ggdc-robot.py -q genome_list.txt -r genome_list.txt -e <your_email> -u 50
```

### Merge ANI and dDDH results into one file
```
taxseedo merge --genome_dir genome_dir/ --input_dir results_dir/ -o merged_output.csv
```

### Visualise pairwise genomic distance betwee query and closest relatives
```
taxseedo visualise -i merged_output.csv -o output.png
```

## Contact
### Ryan James Kennedy (Research Associate)
#### Nanyang Technological University, Singapore Centre for Environmental Life Sciences Engineering
#### E: <ryan.kennedy@ntu.edu.sg> | W: [SCELSE website](www.scelse.sg)