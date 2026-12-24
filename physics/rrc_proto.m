function g = rrc_proto(K, S, alpha, domain)
%RRC_PROTO  Circular root-raised-cosine (RRC) prototype filter of unit energy.
%
%   g = rrc_proto(K, S, alpha) returns the N = K*S sample time-domain RRC
%   prototype sampled on t in {-S/2, -S/2 + 1/K, ..., S/2 - 1/K}, cyclically
%   shifted so g(1) corresponds to t = 0, and normalised to ||g||_2 = 1.
%   Removable singularities at t = 0 and |4*alpha*t| = 1 are replaced by
%   their exact analytical limits.
%
%   g = rrc_proto(K, S, alpha, 'freq') constructs the frequency-domain DFT-grid
%   sampled RRC prototype referenced in Section II-A.

    if nargin < 4 || isempty(domain)
        domain = 'time';
    end

    validateattributes(K, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(S, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(alpha, {'numeric'}, {'scalar', '>=', 0, '<=', 1});

    N = K * S;

    switch lower(domain)
        case 'time'
            t = linspace(-S / 2, S / 2, N + 1);
            t(end) = [];
            t = t(:);

            num = sin(pi * t * (1 - alpha)) + 4 * alpha * t .* cos(pi * t * (1 + alpha));
            den = pi * t .* (1 - (4 * alpha * t).^2);

            g = zeros(N, 1);
            is_zero = abs(t) < 1e-12;
            if alpha > 0
                is_sing = abs(abs(4 * alpha * t) - 1) < 1e-9;
            else
                is_sing = false(N, 1);
            end
            is_reg = ~is_zero & ~is_sing;

            g(is_reg)  = num(is_reg) ./ den(is_reg);
            g(is_zero) = 1 - alpha + 4 * alpha / pi;
            if any(is_sing)
                g(is_sing) = (alpha / sqrt(2)) * ( ...
                    (1 + 2 / pi) * sin(pi / (4 * alpha)) + ...
                    (1 - 2 / pi) * cos(pi / (4 * alpha)));
            end

            g = fftshift(g);
            g = g / norm(g, 2);

        case 'freq'
            % Frequency-domain sampled RRC amplitude response on N-point DFT grid
            f = (-N / 2 : N / 2 - 1)' / S; % normalised frequency in units of 1/T
            af = abs(f);
            G = zeros(N, 1);
            if alpha == 0
                G(af < 0.5) = 1;
                G(abs(af - 0.5) < 1e-12) = 1 / sqrt(2);
            else
                f1 = (1 - alpha) / 2;
                f2 = (1 + alpha) / 2;
                G(af <= f1 + 1e-12) = 1;
                in_tr = (af > f1 + 1e-12) & (af < f2 - 1e-12);
                G(in_tr) = sqrt(0.5 * (1 + cos((pi / alpha) * (af(in_tr) - f1))));
            end
            G_shift = ifftshift(G);
            g = real(ifft(G_shift));
            g = g / norm(g, 2);

        otherwise
            error('rrc_proto:InvalidDomain', 'domain must be ''time'' or ''freq''.');
    end
end
