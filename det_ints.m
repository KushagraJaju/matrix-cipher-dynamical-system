function X = det_ints(N, d, seed, maxv)
%DET_INTS  Deterministic pseudo-random integer matrix (MINSTD generator), same on MATLAB and Octave.
%   Entries uniform-ish in 0..maxv-1. Used instead of rand so figures are reproducible everywhere.
    a = 48271; m = 2^31 - 1; s = seed; X = zeros(N, d);
    for i = 1:N
        for j = 1:d
            s = mod(a * s, m);
            X(i, j) = mod(s, maxv);
        end
    end
end
