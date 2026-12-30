% development script: compute the poles of the B-spline prefilter that are
% tabulated in lib/bspline.hpp (requires the Symbolic Math Toolbox)
%
% The poles of degree n are the roots, inside the unit circle, of the
% polynomial with the B-spline sampled at the integers as coefficients,
%     sum_k beta_n(k) z^(k + floor(n/2)),  k = -floor(n/2) .. floor(n/2)
% see P. Thevenaz, T. Blu, M. Unser, "Interpolation Revisited," IEEE
% Transactions on Medical Imaging, vol. 19, no. 7, pp. 739-758, July 2000.

for n = 2:9
    h = floor(n/2);
    z = sym('z');
    p = sym(0);
    for k = -h:h
        % centered B-spline of degree n at the integer k (exact)
        b = sym(0);
        for j = 0:n+1
            u = sym(k) + sym(n+1)/2 - j;
            if u > 0
                b = b + (-1)^j * nchoosek(sym(n+1),j) * u^n;
            end
        end
        b = b / factorial(sym(n));
        p = p + b * z^(k+h);
    end
    r = vpa(solve(p == 0, z), 30);
    r = sort(double(r(abs(r) < 1)));
    fprintf('degree %d: {', n);
    fprintf(' %.17g,', r);
    fprintf(' }\n');
end
