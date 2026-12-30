% compile the two mex files of scan_corr for the current system
clear; close all;

% release the mex files, in case they are in use
clear mex

mex -setup c++

% debug = '-g';
debug = '';

cppfile = 'scan_corr_mex.cpp';
mex(cppfile,debug,'-largeArrayDims','-DNOMINMAX')


cppfile = 'scan_corr_im_mex.cpp';
mex(cppfile,debug,'-largeArrayDims','-DNOMINMAX')

