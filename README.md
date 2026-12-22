# ESE 502: Spatial Data Analysis (`ese502spatial`)

MATLAB programs, course datasets, lecture notes, and an upcoming companion R package for **ESE 502: Spatial Data Analysis** at the University of Pennsylvania, authored by **Prof. Tony E. Smith**.

This repository was created with Prof. Smith's permission to preserve these course materials as-is and keep them accessible to former students, researchers, and anyone studying spatial data analysis alongside his lecture notebook.

## Attribution & References

All original MATLAB routines, accompanying datasets, and lecture notes are the work of **Prof. Tony E. Smith** (University of Pennsylvania), who authored the entire *Notebook on Spatial Data Analysis* and all of its accompanying MATLAB programs himself and generously made them freely available to his students and to the broader research community. Preserving and sharing decades of rigorous scholarship and teaching materials in this way is a truly generous gift from an extraordinary educator.

- **Prof. Tony E. Smith's Homepage:** https://www.engineering.upenn.edu/~tesmith/
- ***Notebook on Spatial Data Analysis* (Online Lecture Notes):** https://www.engineering.upenn.edu/~tesmith/NOTEBOOK/index.html

## Repository Structure

- `matlab/` — Original MATLAB routines from the course and notebook (556 `.m` files + 2 `.fig` files from Prof. Smith's official student archive `MATLAB_1.zip` plus unique legacy routines, preserved as-is)
- `data/` — Course datasets organized by software (see [data/README.md](data/README.md)):
  - `data/matlab/` — 16 MATLAB (`.mat`) workspaces
  - `data/shapefiles/` — Standalone copies of all 69 ESRI shapefile layers (`.shp`/`.shx`/`.dbf`/`.prj`/`.cpg`) by study area, ready for R (`sf`) or QGIS
  - `data/arcmap/` — Complete ArcMap `.mxd` project folders preserved intact *(opening `.mxd` requires licensed ArcGIS/ArcMap)*
  - `data/jmp/` — JMP `.jmp` data tables *(requires licensed JMP software)*
- `notes/` — Archived PDF chapters from Prof. Smith's *Notebook on Spatial Data Analysis* (34 PDFs; see [notes/README.md](notes/README.md)) plus TA assignment notes in `notes/assignments/`
- `r/` — Upcoming installable R package translating the MATLAB functions into R

## Getting Started (MATLAB)

1. Clone this repository:
   ```bash
   git clone https://github.com/kaloklee/ese502spatial.git
   ```
2. Open MATLAB and add the `matlab/` directory to your MATLAB path:
   ```matlab
   addpath('ese502spatial/matlab')
   ```
3. Load any course workspace from `data/matlab/`, e.g.:
   ```matlab
   load('ese502spatial/data/matlab/eire.mat')
   ```

## License

Released under the [MIT License](LICENSE).
