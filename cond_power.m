function c = cond_power(K, n)
%COND_POWER  2-norm condition number of K^n computed as ||K^n||*||K^-n||.
%   More reliable than cond(K^n) when cond is near 1/eps, because each norm is accurate to ~n*eps.
    Kn = eye(size(K, 1)); Ki = inv(K); Kin = Kn;
    for r = 1:n, Kn = Kn * K; Kin = Kin * Ki; end
    c = norm(Kn) * norm(Kin);
end
