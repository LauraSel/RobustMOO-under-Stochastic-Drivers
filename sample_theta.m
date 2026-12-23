function Thetas = sample_theta(N)

base = default_theta();
Thetas = repmat(base, N, 1);

for j = 1:N
    th = base;

    % --- k3: Normal(-0.005,0.005), trunc [-0.01, 0]
    th.k3 = truncnorm_rnd(-0.005, 0.005, -0.01, 0);

    % --- k4: Weibull(shape=42.5507, scale=2758.44), trunc [2603.5, 2848]
    th.k4 = truncweibull_rnd(42.5507, 2758.44, 2603.5, 2848);

    % --- kL: drinking water network leakage rate, Triang(0.15, 0.3, 0.45) (S6)
    th.kL = tri_rnd(0.15, 0.3, 0.45);

    % --- k7, k10: seasonal profiles revised each year 
    nY = 30;
    t7  = arrayfun(@(k) tri_rnd(1, 1.6, 2.25), (1:nY)');   %  tourism: 1 = no tourists, 2.25 = peak, average 1.6
    s10 = arrayfun(@(k) tri_rnd(0.5, 1, 1.5), (1:nY)');
    th.k7_month = ones(nY,12);
    th.k7_month(:,6:8) = repmat(t7, 1, 3);         % june-august
    th.k10_month = s10 * base.k10_month;          % Tri(0.5 m, m, 1.5 m), may-september

    % --- k13: 10 triangular (min, mode=peak, max)
    th.k13 = zeros(1,10);
    th.k13(1) = tri_rnd(2100,   4200,  6300);
    th.k13(2) = tri_rnd(2100,   4200,  6300);
    th.k13(4) = tri_rnd(2406.5, 4813,  7219.5);
    th.k13(5) = tri_rnd(1650,   3300,  4950);
    th.k13(6) = tri_rnd(2451.5, 4903,  7354.5);
    th.k13(7) = tri_rnd(1325,   2650,  3975);
    th.k13(8) = tri_rnd(565,    1130,  1695);
    th.k13(9) = tri_rnd(5231,   10462, 15693);
    th.k13(10) = tri_rnd(1831,   3662,  5493);
    th.k13(3)= 0;

    % --- k17: triangular
    th.k17 = tri_rnd(0.021, 0.042, 0.063);

    % --- k19: vector
    %[0,0,0.51,0.55,0.51,0.55,1,0.51,0,0.51]; Potential contribution of capillary rise
    th.k19 = base.k19; 
    th.k19(3) = tri_rnd(0.255, 0.51, 0.765);
    th.k19(4) = tri_rnd(0.275, 0.55, 0.825);
    th.k19(5) = tri_rnd(0.255, 0.51, 0.765);
    th.k19(6) = tri_rnd(0.275, 0.55, 0.825);
    th.k19(7) = unifrnd(0.5, 1.0);
    th.k19(8) = tri_rnd(0.255, 0.51, 0.765);
    th.k19(10) = tri_rnd(0.255, 0.51, 0.765);
   

    th.k14 = 0.88 * th.k19;

    % --- k22: 10 uniform
    th.k22 = zeros(1,10);
    th.k22(1) = unifrnd(36, 50);
    th.k22(2) = unifrnd(36, 50);
    th.k22(3) = unifrnd(44, 60);
    th.k22(4) = unifrnd(213, 288);
    th.k22(5) = unifrnd(36, 50);
    th.k22(6) = unifrnd(6, 9);
    th.k22(7) = unifrnd(95, 129);
    th.k22(8) = unifrnd(36, 50);
    th.k22(9) = unifrnd(36, 50);
    th.k22(10)= unifrnd(187, 253);

    Thetas(j) = th;
end
end

% ===== helper: triangular =====
function x = tri_rnd(a, m, b)
% a<=m<=b
u = rand();
if u < (m - a) / (b - a)
    x = a + sqrt(u*(b-a)*(m-a));
else
    x = b - sqrt((1-u)*(b-a)*(b-m));
end
end

% ===== helper: truncated normal =====
function x = truncnorm_rnd(mu, sigma, a, b)
max_tries = 1e5;
for i=1:max_tries
    z = mu + sigma*randn();
    if z >= a && z <= b
        x = z; return;
    end
end
% fallback: clamp 
x = min(max(z, a), b);
end

% ===== helper: truncated Weibull =====
function x = truncweibull_rnd(k_shape, lambda_scale, a, b)
max_tries = 1e5;
for i=1:max_tries
    z = wblrnd(lambda_scale, k_shape);
    if z >= a && z <= b
        x = z; return;
    end
end
% fallback: clamp
x = min(max(z, a), b);
end
