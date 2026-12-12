function Kest = attack_consecutive(Cn, Cn1, p)
%ATTACK_CONSECUTIVE  Full key recovery from Cn = M K^n and Cn1 = M K^(n+1) of the SAME message.
%   K = Cn^-1 Cn1 (needs Cn invertible). No eigenvalues, no knowledge of M or n.
    if nargin >= 3 && ~isempty(p)
        Kest = mod(mod_inv(Cn, p) * mod(Cn1, p), p);
    else
        if rcond(Cn) < 1e-12, error('attack_consecutive:singular', 'Cn is (numerically) singular, attack not applicable.'); end
        Kest = Cn \ Cn1;
        if isequal(Cn, round(Cn)) && isequal(Cn1, round(Cn1)), Kest = round(Kest); end
    end
end
