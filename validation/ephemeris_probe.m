% @file ephemeris_probe.m
% @brief Compare the pinned ephemeris estimator with its own rate on a uniform grid.
% @author Watson
function ephemeris_probe()
  base = fullfile(pwd, 'sdk', 'DistributedMatlab');
  addpath(fullfile(base, 'EphemerisPc', 'src'));
  addpath(fullfile(base, 'ProbabilityOfCollision', 'Utils'));
  addpath(fullfile(base, 'ProbabilityOfCollision', 'Pc3D_Hall_Utils'));
  for part = {'AugmentedMath', 'CovarianceTransformations', 'General', ...
              'LoggingAndStringReporting', 'OrbitTransformations', 'StateCovInterpolation'}
    addpath(fullfile(base, 'Utils', part{1}));
  end
  for i = 1:2
    x = load(sprintf('object%d.dat', i));
    body(i).N = size(x, 1);
    body(i).T = (x(:, 1)' - x(1, 1))/86400;
    body(i).SecPerTimeUnit = 86400;
    body(i).X = x(:, 2:7)';
    body(i).P = reshape(x(:, 8:end)', 6, 6, body(i).N);
  end
  % Save the initial rate grid so the second quadrature chooses its
  % centers from the reference inputs independently of the C++ grid.
  save_default_options('-binary');
  controls = struct('verbose', false, 'MakeOutFile', false, 'SaveInitialSearch', true, ...
                    'outputPath', pwd, 'outputRoot', 'study');
  [hi, lo, nc, report] = EphPc(body(1), body(2), .02, controls);
  published = [nc, hi, lo, report.Ncmn, report.Ncmx, report.Uc];
  load('study_InitSearch.mat', 'out');
  grid = getLebedevSphere(5810);
  settings = struct('bracketing', true, 'UseEqEls', true, 'Fclip', 1.e-4, ...
                    'MSZeroNcdot', 1000, 'use_Lebedev', true, 'POPmaxiter', 200);
  settings.vec_Lebedev = [grid.x grid.y grid.z]';
  settings.wgt_Lebedev = grid.w;
  q = out.Ncdot;
  peaks = find(q(2:end-1)>q(1:end-2) & q(2:end-1)>=q(3:end) & q(2:end-1)>1.e-15)+1;
  centers = [];
  for k = peaks(:)'
    if isempty(centers) || out.T(k)-out.T(centers(end)) > 60/86400
      centers(end+1) = k;
    elseif q(k) > q(centers(end))
      centers(end) = k;
    end
  end
  counts = [];
  low = 0;
  high = 0;
  scatter = 0;
  for k = centers
    times = out.T(k)+linspace(-.7, .7, 81)/86400;
    [v, u, ~, ~, ~, audit] = calc_Ncdot(times, out.eph1, out.eph2, out.ref, ...
                                         out.HBR, settings);
    counts(end+1) = trapz(times, v)*86400;
    low = low+trapz(times, min(audit.Rc))*86400;
    high = high+trapz(times, max(audit.Rc))*86400;
    weighted = counts(end)*trapz(times, u.*v)/trapz(times, v.^2);
    panel = [1 2*ones(1, numel(times)-2) 1]*.7/(numel(times)-1);
    scatter = hypot(scatter, max(weighted, norm(panel.*u)));
  end
  uniform = [sum(counts), -expm1(sum(log1p(-counts))), max(counts), low, high, scatter];
  dlmwrite('comparison.txt', [published; uniform], 'delimiter', ' ', 'precision', 17);
end
