# ScanCorr

## About
ScanCorr is a tool to correct image scanning artifacts (typically from SEM) by fusing two images scanned at orthogonal directions into one corrected image. The method uses a specialized DIC method to correlate the scan-lines between the images, allowing each scan-line to move freely but not to deform or rotate. More details about the method are inside [scan_corr_GUI_Help.txt](scan_corr_GUI_Help.txt).


## Organisation
The main function that does all the work is [scan_corr.m](scan_corr.m), which is designed to be called programmatically, for instance to handle large batches of images. However, most users will interact with [scan_corr_GUI.m](scan_corr_GUI.m) which as the name suggests is a Graphical User Interface. This GUI includes a help, which is exactly [scan_corr_GUI_Help.txt](scan_corr_GUI_Help.txt).

This type of algorithm requires a lot of iterations of many pixels, so to keep computation times reasonable, two mex algorithms are used; [scan_corr_mex.cpp](scan_corr_mex.cpp) and [scan_corr_im_mex.cpp](scan_corr_im_mex.cpp). The first handles the DIC part of scan_corr, the second handles the image interpolation. Both use B-spline interpolation (degree 2 to 9), for which [lib/bspline.hpp](lib/bspline.hpp) is our own implementation of the method of Thevenaz et al. [1], see also Unser et al. [2].

[1] P. Thevenaz, T. Blu, M. Unser, "Interpolation Revisited," IEEE Transactions on Medical Imaging, vol. 19, no. 7, pp. 739-758, July 2000.

[2] M. Unser, A. Aldroubi, M. Eden, "B-spline signal processing: Part I - Theory" and "Part II - Efficient design and applications," IEEE Transactions on Signal Processing, vol. 41, no. 2, pp. 821-848, February 1993.


## Installation
For installation, not much is required, except that the two mex files need to be compiled for your system. To do so, [scan_corr_mex_compile.m](scan_corr_mex_compile.m) is provided which does exactly this. Naturally, your system needs to be configured for mex file compilation, for which I refer the user to the Matlab documentation on the matter. Precompiled mex files are included for Windows (`mexw64`) and macOS on Apple Silicon (`mexmaca64`), on other systems they need to be compiled.

No toolboxes are required on recent versions of Matlab. On older versions, the functions `rms` and `quantile` come from the Signal Processing and the Statistics toolboxes respectively.


## Usage
Start the GUI with `scan_corr_GUI`, or call the function directly:

```matlab
gh = imread('image_H.tif');   % scanned horizontally
gv = imread('image_V.tif');   % scanned vertically
opt.Savename = 'results/image';
out = scan_corr(gh,gv,opt);
```

All options are documented in `help scan_corr`.

The folder [example](example) contains a pair of SEM images (scanned at 0 and 90 degrees) and the script [scan_corr_example.m](example/scan_corr_example.m) that corrects them, which is a quick way to test the installation. In the GUI, add the two images in this order (0 degrees first) and press Go.

The folder `dev` contains the scripts used during development, they are not needed to use the tool.


## License
ScanCorr is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License version 3, see [COPYING.LESSER](COPYING.LESSER) and [COPYING](COPYING). The software is provided without warranty of any kind.
