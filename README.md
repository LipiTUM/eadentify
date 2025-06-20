# EADentify: EIEIO based Lipid Identification

![License](https://img.shields.io/badge/license-MIT-blue.svg)
![Version](https://img.shields.io/badge/version-0.1.0-green.svg)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)

This project automates a workflow for processing data, generating reports, and delivering results. It is designed to be easy to use, customizable, and scalable. Whether you're a developer, data scientist, or business analyst, this tool can help streamline your workflow.

---

## Table of Contents

- [Installation](#installation)
- [Usage](#usage)
  - [User Guide](#user-guide)
  - [Configuration](#configuration)
- [Workflow Overview](#workflow-overview)
- [Examples](#examples)
- [License](#license)
- [Acknowledgments](#acknowledgments)
- [Contact](#contact)

---

## Installation

Follow these steps to install and set up the project locally.

### Prerequisites

Before installing, ensure you have the following installed on your system:

- Python 3.10 or higher
- pip

### Steps

1. **Clone the repository:**

   ```bash
   git clone https://github.com/cemilcansaylan/ead.git
   cd ead
   # If you want to create a conda enviroment
   ./install.sh
   # If you want to have on your base enviroment
   pip install -r requirements.txt
   NOTE: requires pre-download of ALEX123db
    ```

## Usage

### User Guide

This section provides a step-by-step guide on how to use the workflow automation tool.

#### Step 1: Configure the Workflow

Edit the config.yaml file to define your workflow settings. Here's an example configuration:

```yaml
io:
  import_dir: "Input directory holds mgf or mzml files"
  output_dir: "output directory, results and log will be written"
  write_results: True 
sumspecies: # Sum species level paramters
  rt_tolerance: 25.0
  mz_tolerance: 0.01
  median_factor: 0.1
headgroup: # head group identification level paramters
  hg_tolerance: 0.025
  percentile: 90
  percentage_headgroups: 0.3
sn_position: # sn group identification paramters
  sn_tolerance: 0.025
db_position: # double bond identification paramters
  db_tolerance: 0.025
process:
  show_max: 5
  combine_spectra: False
  do_parallel: True
  number_of_cpu: 4
```

#### Step 2: Run the Workflow

Execute the workflow using the following command:

``` bash
python -m eadentify -c ./config.yaml
```

or 

```python
>>> from eadentify.ead_identification import run
>>> run("./config.yaml")
```

