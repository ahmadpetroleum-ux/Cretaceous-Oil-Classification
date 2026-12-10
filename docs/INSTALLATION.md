# Research code — Environment setup (V1.0.0)

Research reproducibility documentation.

## Prerequisites
Use Python 3.13.5, a writable local directory, and internet access for dependency installation. Obtain Python from python.org or an appropriate trusted distribution. Extract the complete archive; do not run from inside the ZIP. Keep a pristine copy. The commands below assume the terminal is in the extracted directory containing `run_all.py` and `requirements.txt`.

## Windows (PowerShell)
```powershell
py -3.13 --version
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe run_all.py --mode check
```
Confirm the version is 3.13.5 before proceeding. Calling the virtual environment interpreter directly avoids activation-policy changes. If `py` is unavailable, use the full path to the installed Python interpreter.

## Linux and macOS (shell)
```sh
python3.13 --version
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
.venv/bin/python run_all.py --mode check
```
Confirm Python 3.13.5. If venv support is missing, install it using the distribution's supported mechanism. Do not install dependencies into the system Python. On macOS use an interpreter matching the machine architecture.

## Alternative: Conda
From the repository root, with Conda installed:
```sh
conda env create -f environment.yml
conda activate oil-classification
python --version
python -m pip check
python run_all.py --mode check
```
The supplied environment file specifies conda-forge, Python 3.13.5 and pip installation from requirements.txt. This alternative has not been independently tested.

## Pinned direct dependencies
- `numpy==2.3.5`
- `pandas==2.2.3`
- `scipy==1.17.0`
- `scikit-learn==1.8.0`
- `matplotlib==3.10.8`
- `python-docx==1.2.0`
- `arviz==1.1.0`
- `threadpoolctl==3.6.0`

## Acceptance and troubleshooting
The check command must exit with status zero and print the PASS message described in QUICK_START.md. This checks stored artifacts, not independent refitting. If installation fails, capture the complete pip error, operating system, architecture and Python version. Do not silently relax pins. A missing wheel may require a compatible platform or a documented source build. If imports fail, confirm that the interpreter used for pip is the same interpreter used to run the scripts. If a data file is missing, re-extract the full archive. Do not edit reference files to bypass assertions. For support contact the corresponding author, Ali Shekarifard (ashekary@ut.ac.ir).

## Scope of installation checks
These instructions are derived from the supplied source and environment specifications. Fresh installation on Windows, Linux and macOS has not yet been tested. Direct dependency pins do not constitute a complete transitive lockfile. Full refresh/refit execution remains pending independent end-to-end testing.
