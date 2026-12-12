function Y = rel_noise(X, eps_rel, seed)
%REL_NOISE  Deterministic relative perturbation of size <= eps_rel per entry: Y = X.*(1+E), |E|<=eps_rel.
%   Models storing/transmitting the ciphertext with ~log10(1/eps_rel) correct digits (same on MATLAB/Octave).
    U = det_ints(size(X, 1), size(X, 2), seed, 10001) / 10000;   % in [0,1]
    Y = X .* (1 + eps_rel * (2 * U - 1));
end
