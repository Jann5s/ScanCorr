% Example: correct a pair of SEM images with scan_corr
%
% The two images show the same area of a sample, the first is scanned
% horizontally (0 degrees), the second vertically (90 degrees). The results
% are saved in the folder example/results.

% the folder of this file, and of scan_corr
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));

% read the two images
gh = imread(fullfile(here,'Scan6_CtrlF_0deg.tif'));
gv = imread(fullfile(here,'Scan6_CtrlF_90deg.tif'));

% options, all others are left at their defaults (see: help scan_corr)
opt.Savename = fullfile(here,'results','Scan6_CtrlF');
opt.ROI = 50;      % exclude 50 px along each edge
opt.Verbose = 1;

% correct
out = scan_corr(gh,gv,opt);

% the corrected image is out.im, the residual between the two corrected
% images is out.R, which should look like noise without structure
figure;
subplot(1,2,1);
imagesc(out.im); axis image off; colormap(gca,gray);
title('corrected image');
subplot(1,2,2);
imagesc(out.R); axis image off; colorbar;
title('residual');
