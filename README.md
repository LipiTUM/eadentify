# **EADentify: EIEIO-Based Lipid Identification**

![License](https://img.shields.io/badge/license-GPL--3.0-blue.svg)
![Version](https://img.shields.io/badge/version-0.1.0-green.svg)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)

**EADentify** automates the workflow for lipid identification using **Electron-Activated Dissociation (EAD)** data.  
It provides streamlined tools for data processing, report generation, and result delivery — built to be **user-friendly**, **customizable**, and **scalable**.  
Whether you're a **developer**, **data scientist**, or **researcher**, EADentify helps simplify and accelerate your lipidomics workflow.

---

## **Table of Contents**

- [Installation](#installation)
- [Usage](#usage)
  - [User Guide](#user-guide)
  - [Configuration](#configuration)
- [License](#license)
- [Contact](#contact)

---

## **Installation**

Follow these steps to install and set up **EADentify** locally.

### **Prerequisites**

Make sure your system has:

- Python **3.10+**
- **pip** (Python package manager)
- A pre-downloaded **ALEX123db** database

### **Steps**

1. **Clone the repository:**

   ```bash
   git clone https://github.com/cemilcansaylan/ead.git
   cd ead
   ```

2. **Install dependencies:**

   - **Option 1: Create a Conda environment**
     ```bash
     ./install.sh
     ```

   - **Option 2: Install directly into your base environment**
     ```bash
     pip install -r requirements.txt
     ```

---

## **Usage**

### **User Guide**

#### **Step 1: Configure the Workflow**

Edit the `config.yaml` file to define your workflow parameters.  
Example configuration:

```yaml
io:
  import_dir: "path/to/input_dir"      # Directory containing mgf or mzML files
  output_dir: "path/to/output_dir"     # Directory where results and logs will be saved
  write_results: True 

sumspecies:                            # Sum species level parameters
  rt_tolerance: 25.0
  mz_tolerance: 0.01
  median_factor: 0.1

headgroup:                             # Headgroup identification parameters
  hg_tolerance: 0.025
  percentile: 90
  percentage_headgroups: 0.3

sn_position:                           # sn-position identification parameters
  sn_tolerance: 0.025

db_position:                           # Double bond identification parameters
  db_tolerance: 0.025

process:
  show_max: 5
  combine_spectra: False
  do_parallel: True
  number_of_cpu: 4
```

#### **Step 2: Run the Workflow**

You can execute the workflow in two ways:

**From the command line:**
```bash
python -m eadentify -c ./config.yaml
```

**From a Python script or interactive session:**
```python
from eadentify.ead_identification import run
run("./config.yaml")
```

---

## **License**

This project is licensed under the **GNU General Public License v3.0**.  
See the [LICENSE](LICENSE) file for more details.
