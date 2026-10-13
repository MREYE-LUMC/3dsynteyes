# 3D SyntEyes

3D SyntEyes are stochastic eye models that combine [SyntEyes](https://doi.org/10.1167/iovs.15-18067) with a three-dimensional model of the retinal shape.
Each generated eye contains the full SyntEyes biometry, including the corneal and lens surfaces, and a retinal ellipsoid whose radii match the eye's axial length.
Where eye models often assume a spherical retina with a fixed 12 mm radius, 3D SyntEyes reproduce the variation in retinal shape observed in the healthy population.

The retinal model and its validation are described in van Dam NP, van Vught L, Rozema JJ, Habraken SJM, Beenakker JWM. Three-dimensional stochastic retinal models for synthetic eye-models. Preprint, 2026.

## License

The code is provided as is, without any warranty, under the [CC0 1.0 Universal license](LICENSE).
This dedicates the code to the public domain: you can copy, modify and distribute it, also for commercial purposes, without asking permission.

Although the license does not require it, we kindly ask you to cite the articles listed under [Referencing](#referencing) if you use this code for your research.

## Basic usage

### Try it online

3D SyntEyes can most easily be created online at [demo.mreye.nl/synteyes](https://demo.mreye.nl/synteyes).
The online demo generates up to 1000 eyes at once, which can be downloaded as CSV or JSON, and calculates retinal radii for a given axial length.

### Run the notebook

To run the code locally, clone this repository and install the requirements:

```
git clone https://github.com/MREYE-LUMC/3dsynteyes.git
cd 3dsynteyes
pip install -r requirements.txt jupyterlab
jupyter lab demo_3d_synteyes.ipynb
```

The [`demo_3d_synteyes.ipynb`](demo_3d_synteyes.ipynb) notebook consists of two parts:

1. **Create 3D SyntEyes.** Set `n_eyes` to the number of eyes to generate. The result is a `pandas.DataFrame` with one row per eye; the notebook describes all columns. It can be saved with, for example, `synteyes.to_csv("synteyes.csv", index=False)`.
2. **Create retina radii from axial length.** Set `axial_length` (20–30 mm) to generate the retinal radii for an eye with that axial length.

[`requirements.txt`](requirements.txt) lists the package versions used for the manuscript (with Python 3.13).


### Raytracing

3D SyntEyes are also available in [Visisipy](https://github.com/MREYE-LUMC/visisipy), an open-source Python package for vision simulations, which can be used to raytrace the generated eyes.

## Model

### SyntEyes

The ocular biometry is generated with the SyntEyes model of Rozema et al.[^synteyes]: a two-component multivariate Gaussian mixture model fitted to clinical population data.
It provides, among others, the axial length, anterior chamber depth, lens geometry, refractive indices, and the anterior and posterior corneal surfaces as Zernike coefficients.
The model parameters are stored in [`modeldata.json`](modeldata.json).

### Retinal shape

The retinal shape is described by an ellipsoid with radii in the nasal-temporal, inferior-superior and posterior-anterior directions.
These radii were determined in 94 healthy subjects by fitting an ellipsoid to the posterior 240 degrees of the retina on 7T MRI[^vanvught].
The joint distribution of the axial length and the three radii is described by a single Gaussian model.
For each generated eye, the retinal radii are sampled from this model conditioned on the eye's axial length.
The mean and covariance of the model are given in the notebook and in Supplement 2 of the manuscript.

## Repository contents

- [`demo_3d_synteyes.ipynb`](demo_3d_synteyes.ipynb): notebook to create 3D SyntEyes and retinal radii.
- [`support_functions.py`](support_functions.py): functions to sample SyntEyes and conditional retinal radii.
- [`modeldata.json`](modeldata.json): parameters of the original SyntEyes model.
- [`requirements.txt`](requirements.txt): Python packages and the versions used for the manuscript.

## Referencing

When publishing results obtained with this code, please cite the article describing the retinal model:
van Dam NP, van Vught L, Rozema JJ, Habraken SJM, Beenakker JWM. Three-dimensional stochastic retinal models for synthetic eye-models. Preprint, 2026.

Please also cite the original SyntEyes article:
Rozema JJ, Rodriguez P, Navarro R, Tassignon MJ. SyntEyes: A Higher-Order Statistical Eye Model for Healthy Eyes. Invest Ophthalmol Vis Sci. 2016;57(2):683–691. [doi:10.1167/iovs.15-18067](https://doi.org/10.1167/iovs.15-18067)

## Contact

Feel free to contact us for any inquiries:

- N.P. van Dam ([email](mailto:n.p.van_dam@lumc.nl))
- J.W.M. Beenakker ([email](mailto:j.w.m.beenakker@lumc.nl))

Or visit [our website](https://mreye.nl) to discover more of our research.

[//]: ## (References)
[^synteyes]: Rozema JJ, Rodriguez P, Navarro R, Tassignon MJ. SyntEyes: A Higher-Order Statistical Eye Model for Healthy Eyes. Invest Ophthalmol Vis Sci. 2016;57(2):683–691. https://doi.org/10.1167/iovs.15-18067
[^vanvught]: van Vught L, Shamonin DP, Luyten GPM, Stoel BC, Beenakker JWM. MRI-based 3D retinal shape determination. BMJ Open Ophthalmology. 2021;6(1):e000855. https://doi.org/10.1136/bmjophth-2021-000855
