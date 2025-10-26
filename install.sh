#!/bin/bash

# Enable strict error checking
	set -eo pipefail

# Constants
DATABASE_DIR="${PWD}/src/eadentify/database/alex123"
ENV_NAME="eadentify"
PYTHON_VERSION="3.12"

# Function to print colored messages
print_message() {
    local color=$1
    local message=$2
    case $color in
        green) echo -e "\033[32m[+] ${message}\033[0m" ;;
        red) echo -e "\033[31m[!] ${message}\033[0m" ;;
        yellow) echo -e "\033[33m[?] ${message}\033[0m" ;;
        *) echo "[ ] ${message}" ;;
    esac
}

# Check if conda is available
if ! command -v conda &> /dev/null; then
    print_message red "Conda not found. Please install Anaconda/Miniconda first."
    exit 1
fi
conda config --add channels defaults


# Create database directory
print_message green "Creating database"
mkdir -p "${DATABASE_DIR}" || {
    print_message red "Failed to create directory ${DATABASE_DIR}"
    exit 1
}

# Zenodo URL (replace with actual link)
ZENODO_URL="https://zenodo.org/records/17434029/files/alex123_db.h5?download=1"
ZENODO_FILE_NAME="alex123_db.h5"
DB_PATH="${DATABASE_DIR}/${ZENODO_FILE_NAME}"

# Check and download if needed
if [ -f "$DB_PATH" ]; then
    print_message yellow "Database file already exists, skipping download."
else
    print_message green "Downloading database file from Zenodo..."
    if ! wget -q -O "$DB_PATH" "$ZENODO_URL"; then
        print_message red "Failed to download database file from Zenodo"
        exit 1
    fi
    print_message green "Download completed successfully."
fi

# # Download database file
# print_message green "Downloading database file..."
# gdown "${GDOWN_FILE_ID}" -O "${DATABASE_DIR}" || {
#     print_message red "Failed to download database file"
#     exit 1
# }

# Create conda environment if it doesn't exist
if conda env list | grep -q "${ENV_NAME}"; then
    print_message yellow "Conda environment ${ENV_NAME} already exists"
else
    print_message green "Creating conda environment ${ENV_NAME} with Python ${PYTHON_VERSION}"
    conda create -n "${ENV_NAME}" python="${PYTHON_VERSION}" -y || {
        print_message red "Failed to create conda environment"
        exit 1
    }
fi

# Activate environment
source "$(conda info --base)/etc/profile.d/conda.sh"  
conda activate "${ENV_NAME}" || {  
    print_message red "Failed to activate conda environment: ${ENV_NAME}"  
    exit 1  
}

print_message green "Successfully activated conda environment: ${ENV_NAME}"
print_message yellow "Python path: $(which python)"
print_message yellow "Python version: $(python --version 2>&1)"

# Install package
print_message green "Installing EADentify package..."
pip install -e . || {
    print_message red "Failed to install EADentify"
    exit 1
}

# Verify installation
print_message green "Verifying installation..."
python -c "
try:
    import eadentify
    print('\033[32m[+] EADentify installed successfully!\033[0m')
except ImportError as e:
    print('\033[31m[!] Installation failed! Error:', e, '\033[0m')
    exit(1)
"

print_message green "Setup completed successfully!"
