<div align="center">

# MultIHeaTS

MultIHeaTS is a Multi-layered Implicit Heat Transfer Solver originally developed to
investigate coupled multi-physical processes at the surface of the Jovian moon Europa. We adopted this model to Saturnian moon Enceladus.

## Original project

- **Original repository:** https://github.com/cmergny/MultIHeaTS
- **Original developers:** C. Mergny and F. Schmidt
- **Original documentation:** DOI [10.3847/PSJ/ad6d6e](https://iopscience.iop.org/article/10.3847/PSJ/ad6d6e),

<div align="center">
   <img src="mheats_logo.png" width="150" style="margin-left: 500px;" />
</div>
<p>

</div>

## Modifications and additional developments

This repository includes modifications and extensions to the original SMRT code. These include:

- Different conductivity fomulations in creating profile
- Temeprature as condition in solver
- Different approach to descritize the rpofile 
- Main files to run simulations for Enceladus case


<!--*Note: This list should be updated as new features are added.*-->

## Installation

### 1. Create a Conda environment

```bash
conda create -n mheats 
conda activate mheats
```

### 2. Install the required dependencies

```bash
conda install numpy scipy xarray pandas matplotlib
```

### 3. Clone this repository

```bash
git clone https://github.com/Rosh-2023/MultIHeaTS.git
```

### 4. Configure PYTHONPATH permanently

Python needs to know where the cloned SMRT repository is located.

**For macOS/Linux:**

Open your shell configuration file:

```bash
vi ~/.bashrc
```

For users of Zsh (the default shell on modern macOS), use:

```bash
vi ~/.zshrc
```

Add the following line at the end of the file, replacing the path with the actual absolute path to the cloned repository:

```bash
export PYTHONPATH="$PYTHONPATH:/the/full/path/to/multiheats"
```

Where "/the/full/path/to/multiheats" is the path where src folder is located. Save the file and reload the configuration:

```bash
source ~/.bashrc
```

For Zsh, use:

```bash
source ~/.zshrc
```

**For Windows:**

1. Search for **Edit the system environment variables** in the Windows Start menu.
2. Open **Environment Variables**.
3. Under *User variables*, select **New**.
4. Set the variable name to `PYTHONPATH`.
5. Set its value to the full path of the cloned repository, for example:

   `C:\Users\your_username\MultIHeaTS`

6. Click OK to save the changes and restart your terminal.

### 5. Verify the installation

Activate the Conda environment and run:

```bash
python -c "import multiheats; print('multiheats imported successfully')"
```


# Citation

If you use this code or parts of this code in your work, please cite the following article:

C. Mergny and F. Schmidt, _MultIHeaTS: A Fast and Stable Thermal Solver for Multilayered Planetary Surfaces_, PSJ, DOI [10.3847/PSJ/ad6d6e](https://iopscience.iop.org/article/10.3847/PSJ/ad6d6e), 2024

# License

MultIHeaTS is distributed under the terms of the GNU GPL License Version 3. A complete version of the license is available in the COPYING file in this repository. Any contribution made to this project will be licensed under the GNU GPL License Version 3.
