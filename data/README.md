# Course Datasets

Spatial datasets from Prof. Tony E. Smith's **ESE 502: Spatial Data Analysis** course at the University of Pennsylvania, organized by software environment:

- **`matlab/`** — 16 MATLAB (`.mat`) workspaces used directly with the routines in `../matlab/` (`bodmin.mat`, `clinton.mat`, `cobalt_1.mat`, `cobalt_2.mat`, `eire.mat`, `eng_mort.mat`, `forest.mat`, `Iowa.mat`, `larynx.mat`, `lymphoma.mat`, `Manganese.mat`, `myrtles.mat`, `nickel.mat`, `redwoods.mat`, `s_amer.mat`, `volcanoes.mat`).
- **`arcmap/`** — ArcMap map documents (`.mxd`) and ESRI shapefiles (`.shp`/`.dbf`/`.prj`/`.shx`) for the GIS portions of the course (`Cobalt_2`, `Eire`, `Eng_Mort`, `Eng_Temp`, `Forest`, `Iowa`, `Lar_Cancer`, `Lymphoma`, `Myrtles`, `Phil_Housing`, `S_amer`, `United_States`, `Volcanoes`).
  - *Note:* Opening `.mxd` project files requires licensed **ArcGIS / ArcMap** software, which is not included here. However, the underlying shapefiles (`.shp`) can also be read directly in open-source tools such as **R** (`sf::st_read()`) or **QGIS**.
- **`jmp/`** — JMP data tables (`.jmp`, including `Venice.jmp`) used for exploratory and statistical exercises in the course.
  - *Note:* Opening `.jmp` files natively requires licensed **JMP** software, which is not included here.
