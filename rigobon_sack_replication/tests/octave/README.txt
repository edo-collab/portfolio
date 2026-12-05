How the MATLAB code was tested without MATLAB
=============================================
The .m files were executed unchanged in GNU Octave 8.4 (with the io package),
end to end (run_all.m with reduced bootstrap draws). Octave has no readcell,
so this folder contains a TEST-ONLY shim, readcell.m, that emulates it with
Octave's xlsread. Do NOT add this folder to the MATLAB path: MATLAB has its
own readcell.

To reproduce the test in Octave:
    pkg load io
    addpath('tests/octave');      % the shim
    graphics_toolkit('gnuplot');  % for headless printing
    run_all

Every deterministic number (Tables I-II, all point estimates and roots, GMM,
robustness, 24 extension runs, 280 rolling windows, surprise construction)
agreed with the independent Python implementation to about 1e-9 (relative),
which is the rounding of the CSV files. Bootstrap statistics differ by
Monte-Carlo noise because each program draws different random numbers.
In Octave, "&" in figure titles is shown as a space by the gnuplot renderer;
MATLAB displays it normally.
