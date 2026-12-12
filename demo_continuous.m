function R = demo_continuous()
%DEMO_CONTINUOUS  Module II analogue: dX/dt = X*A (row convention), C(t) = M*expm(A t).
%   Stable iff Re(mu)<0; relation to the discrete key K = expm(A*h): |lambda_K| = exp(h*Re mu).
    M = [3 1; 2 5]; t = linspace(0, 6, 121);
    A = {[-1 2; 0 -2.5], [0 2; -2 0], [0.4 1; 0 0.2], [-0.2 3; -3 -0.2]};
    names = {'stable node (Re\mu<0)', 'centre (Re\mu=0)', 'unstable (Re\mu>0)', 'stable spiral'};
    f = figure('visible', 'off'); R.maxdiff = 0; R.eig = cell(1, 4);
    for k = 1:4
        nr = zeros(size(t));
        for i = 1:numel(t), nr(i) = norm(M * expm(A{k} * t(i)), 'fro'); end
        subplot(2, 2, k); semilogy(t, nr, 'LineWidth', 1.5); grid on; title(names{k}); xlabel('t'); ylabel('||C(t)||_F');
        mu = eig(A{k}); R.eig{k} = mu; h = 1; lamK = eig(expm(A{k} * h));
        R.maxdiff = max(R.maxdiff, max(abs(sort(abs(lamK)) - sort(exp(h * real(mu))))));
        fprintf('A%d: eig = %s, Re max = %+.2f -> %s; |eig(expm(A))| vs exp(Re mu) max diff %.1e\n', k, mat2str(mu.', 3), max(real(mu)), names{k}, R.maxdiff);
    end
    save_fig(f, 'fig_continuous');
end
