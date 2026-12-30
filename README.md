# CRS and DRS Dynamic Investment/Cash Models

Fortran implementations of a constant-returns-to-scale (CRS) and a decreasing-returns-to-scale (DRS)dynamic investment model with cash holdings.

## Model Overview

Firms use capital in a either technology to generate operating income. Each period they choose investment and cash holdings subject to adjustment costs and external financing costs. The model is solved via value function iteration and simulated to produce moments matched to Compustat data. Model details are in `model_sketch_brief.pdf`.

## Folder Structure

```
├── DRS/                     # Decreasing returns model code
├── CRS/                     # Constand returns model code
