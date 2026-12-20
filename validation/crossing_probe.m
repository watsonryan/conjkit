% @file crossing_probe.m
% @brief Isolate time and angular quadrature using CARA's own ephemeris rate function.
% @author Watson
function crossing_probe()
  base = fullfile(pwd, 'sdk', 'DistributedMatlab');
  addpath(fullfile(base, 'EphemerisPc', 'src'));
  addpath(fullfile(base, 'ProbabilityOfCollision', 'Utils'));
  addpath(fullfile(base, 'ProbabilityOfCollision', 'Pc3D_Hall_Utils'));
  for part = {'AugmentedMath', 'CovarianceTransformations', 'General', ...
              'LoggingAndStringReporting', 'OrbitTransformations', 'StateCovInterpolation'}
    addpath(fullfile(base, 'Utils', part{1}));
  end
  t = [0 2 4 5 6 8 10];
  opts = struct('verbose', false, 'MakeOutFile', false, 'SaveInitialSearch', false, ...
                'taua', 1/86400, 'taub', 9/86400);
  rows = [];
  for variance = [0 1.e-6]
    for i = 1:2
      body(i).N = numel(t);
      body(i).T = t/86400;
      body(i).SecPerTimeUnit = 86400;
      body(i).X = [7000+.03*(i-1)+0*t; 7.5*t; (i-1)*.1*(t-5); ...
                   0*t; 7.5+0*t; (i-1)*.1+0*t];
      p = full(diag([(2*i+4)^2*ones(1,3) variance*ones(1,3)]))*1.e-6;
      body(i).P = repmat(p, 1, 1, numel(t));
    end
    [~, ~, nc, report] = EphPc(body(1), body(2), .005, opts);
    assert(abs(nc - trapz(report.T, report.Ncdot)*86400) < 1.e-16);
    settings = struct('bracketing', true, 'UseEqEls', true, 'Fclip', 1.e-4, ...
                      'MSZeroNcdot', 1000, 'use_Lebedev', true, 'POPmaxiter', 200);
    values = [variance nc];
    for n = [0 16 32]
      if n == 0
        grid = getLebedevSphere(5810);
        settings.vec_Lebedev = [grid.x grid.y grid.z]';
        settings.wgt_Lebedev = grid.w;
      else
        % Split on the plane perpendicular to the relative velocity. Gauss-Legendre
        % on each hemisphere resolves the zero-dispersion kink in the inward speed.
        k = (1:n-1)';
        c = k./sqrt(4*k.^2-1);
        [V,D] = eig(diag(c,1)+diag(c,-1));
        u = (diag(D)+1)/2;
        z = repmat([u;-u],1,64);
        phi = (0:63)*2*pi/64;
        x = sqrt(1-z.^2).*cos(phi);
        y = sqrt(1-z.^2).*sin(phi);
        settings.vec_Lebedev = [x(:) y(:) z(:)]';
        settings.wgt_Lebedev = repmat((V(1,:).^2)',128,1)*2*pi/64;
      end
      times = linspace(4,6,161);
      v = calc_Ncdot(times/86400, report.eph1, report.eph2, report.ref, .005, settings);
      values(end+1) = trapz(times, v);
    end
    rows(end+1,:) = values;
  end
  dlmwrite('crossing.txt', rows, 'delimiter', ' ', 'precision', 17);
end
