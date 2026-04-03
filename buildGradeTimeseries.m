function gradeTs = buildGradeTimeseries(simStop_s, dt_s, opts)
% buildGradeTimeseries  Create a time-based grade signal from a distance-based random road.
%
% Output:
%   gradeTs : timeseries of unitless grade (e.g., 0.05 = 5%) sampled at dt_s
%
% Requires:
%   - A speed trace v(t) that matches your sim (WLTC, etc.)
%   - A distance-based grade generator (see makeRandomRoadProfile below)

arguments
    simStop_s (1,1) double {mustBePositive}
    dt_s (1,1) double {mustBePositive} = 0.1
    opts.maxGrade (1,1) double = 0.08
    opts.minWavelength_m (1,1) double = 500
    opts.maxWavelength_m (1,1) double = 5000
    opts.maxGradeRate_per_m (1,1) double = 2e-4
    opts.seed (1,1) double = 1
    opts.extraDistanceMargin (1,1) double = 2000  % generate beyond expected
end

% 1) Time base
t = (0:dt_s:simStop_s)';

% 2) Get cycle speed v(t) [m/s] for the same time base
% You must implement this function for your specific cycle source.
v_mps = getCycleSpeed_mps(t, 'WLTC_class_3b');  % <-- replace with your WLTC speed source

% 3) Displacement x(t) [m]
x_m = cumtrapz(t, v_mps);
xEnd_m = x_m(end);

% 4) Build distance grid for road generation
dxRoad_m = 1;  % spatial resolution of road profile
xRoad_m = (0:dxRoad_m:(xEnd_m + opts.extraDistanceMargin))';

% 5) Generate random distance-based grade profile g(x)
prof = makeRandomRoadProfile(xRoad_m, opts);
g_x = prof.grade;

% 6) Map g(x) -> g(t) via x(t)
g_t = interp1(xRoad_m, g_x, x_m, "pchip", "extrap");

% 7) Output timeseries for From Workspace
gradeTs = timeseries(g_t, t);
gradeTs.Name = "roadGrade";
gradeTs.DataInfo.Unit = "1"; % unitless
end

function prof = makeRandomRoadProfile(x_m, opts)
rng(opts.seed);
dx = mean(diff(x_m));
N  = numel(x_m);

w = randn(N,1);

% Spatial frequency (cycles/m)
f = (0:N-1)'/(N*dx);
f(f > 0.5/dx) = f(f > 0.5/dx) - 1/dx;

f_hi = 1/opts.minWavelength_m;
f_lo = 1/opts.maxWavelength_m;

af = abs(f);
mask = (af >= f_lo) & (af <= f_hi);

G = real(ifft(fft(w) .* mask));

% Scale to max grade
G = G / max(abs(G) + eps) * opts.maxGrade;

% Limit grade-rate
dGdx = [0; diff(G)] / dx;
dGdx = max(min(dGdx, opts.maxGradeRate_per_m), -opts.maxGradeRate_per_m);
G = cumsum(dGdx) * dx;
G = G / max(abs(G) + eps) * opts.maxGrade;

z = cumtrapz(x_m, G);
z = z - (x_m / x_m(end)) * z(end);

prof.x_m = x_m;
prof.grade = G;
prof.z_m = z;
end

function v_mps = getCycleSpeed_mps(t, CycleName)
    arguments
        t (:,1) double
        CycleName (1,1) string = "WLTC_class_3b"
    end
    
    persistent allCycles
    if isempty(allCycles)
        thisFileDir = fileparts(mfilename('fullpath'));
        matPath = fullfile(thisFileDir, 'Drive Cycles', 'drivingcycledata', 'cycles_wltc.mat');
        allCycles = load(matPath);
    end
    
    key = char(CycleName);
    
    if ~isfield(allCycles, key)
        error("Cycle '%s' not found in cycles_wltc.mat.", key);
    end
    
    ts = allCycles.(key);
    assert(issorted(ts.Time(:)), "Cycle timeseries.Time must be increasing.");
  
    tCycle = ts.Time(:);
    vCycle = ts.Data(:);
    
    tEnd = tCycle(end);
    if tEnd <= 0
        error("Cycle '%s' has non-positive duration.", key);
    end
    
    % Map requested time into [0, tEnd)
    tWrapped = mod(t, tEnd);
    
    % Ensure exact end points behave nicely:
    % If you want tEnd to map to tEnd (instead of 0), use this:
    tWrapped(tWrapped == 0 & t > 0) = tEnd;
    
    % Interpolate on the wrapped time
    v_kph = interp1(tCycle, vCycle, tWrapped, 'linear', 'extrap');
    
    % Convert km/h -> m/s and clamp
    v_mps = v_kph * (1000/3600);
    v_mps(v_mps < 0) = 0;

end
