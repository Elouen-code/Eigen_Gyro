# Eigen_Gyro

A numerically efficient solver of the 2D local gyrokinetic dispersion relation, with a Python-friendly user interface. The solver relies on the bracketing algorithm developed in [2] to solve the eigenvalues of the gyrokinetic 2D dispersion relation (the roots of the dielectric function). An implemented dielectric function for a slab ITG with magnetic curvature and without magnetic shear (formulation from [1]) is already available in the solver. The solver could also accept an arbitrary dielectric function defined by the user to model tuned local gyrokinetic instability. See the following papers for details:

[1] [https://doi.org/10.1016/j.jcp.2014.03.017](https://doi.org/10.1016/j.jcp.2014.03.017)

[2] [https://dx.doi.org/10.1088/1361-6587/aa9e27](https://dx.doi.org/10.1088/1361-6587/aa9e27)

How to Compile:
============

To use the already implemented ITG dispersion relation, you need to compile the jnm library as follows (this command must be executed in the jnm folder):
```
./configure
make
```

You probably need gfortran. (i.e. `sudo pacman -Sy gcc-fortran`, or `sudo apt install gfortran`).
Note that you could also need to install meson (e.g. `sudo pacman -Sy meson` or `sudo apt install meson ninja-build`).

How to Use:
==========
If you want to use the Eigen_Gyro solver in your project, you can include the folder in your project and acces to it through the Python wrapper:

```
from Eigen_Gyro.egy_linsolver import Eigen_solver

# Initiate solver instance
egy = Eigen_solver()

# Solve
egy.run()

```

All the features of the solver are described in the file example.py, which could be seen as a tutorial guide. Some practical examples with ITG are available in example_2D_ITG.py and example_1D_ITG.py. The wrapper is able to treat arrays. Notice that the solver needs the following Python libraries: numpy, tqdm, and scipy.optimize (matplotlib is also needed to run the example).

