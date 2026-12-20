% @file credibility_probe.m
% @brief Evaluate verified CARA credibility functions on precomputed, synthetic overlap inputs.
% @author Watson
function credibility_probe()
  base = fullfile(pwd, 'sdk', 'DistributedMatlab');
  addpath(fullfile(base, 'CredibilityOfCollision'));
  addpath(fullfile(base, 'ProbabilityOfCollision', 'Utils'));
  addpath(fullfile(base, 'Utils', 'General'));

  % Use the provided principal plane, bypassing encounter propagation.
  p = load('planes.dat');
  disk = zeros(rows(p), 1);
  for i = 1:rows(p)
    model.PcMSOutput.Pc2DInfo = struct('xmiss', p(i, 2), 'ymiss', p(i, 3), ...
                                      'xsigma', p(i, 4), 'ysigma', p(i, 5));
    disk(i) = Uc2D_Credibility([], [], [], [], [], [], p(i, 1), model);
  end

  % Nc3DInfo stores orbital states in km and km/s, but HBR in meters.
  data = load('history.dat');
  count = rows(data);
  info = struct('Converged', true, 'HBR', 1, 'Teph', data(:, 1)', ...
                'POPconv', true(1, count), 'params', struct('Fclip', 1e-4));
  info.xu = data(:, 2:7)' / 1e3;
  info.Ps = zeros(6, 6, count);
  for i = 1:count
    A = reshape(data(i, 8:16), 3, 3)';
    B = reshape(data(i, 17:25), 3, 3)';
    C = reshape(data(i, 26:34), 3, 3)';
    info.Ps(:, :, i) = [A B'; B C] / 1e6;
  end
  model.PcMSOutput.Nc3DInfo = info;
  [peak, series] = Uc3D_Credibility([], [], [], [], [], [], info.HBR, model);
  assert(series.Converged && isequal(info.Teph, series.Teph));
  assert(numel(series.Uc3Deph) == count && peak == max(series.Uc3Deph));
  dlmwrite('source.dat', [disk; series.Uc3Deph(:); peak], 'precision', 17);

  % Independent angular solve using the exact local objective in the pinned file.
  % Initialize from the mean direction, without access to any target or native scores.
  options = optimset('Display', 'off', 'TolX', 1e-10, 'TolFun', 1e-14, ...
                     'MaxIter', 1000, 'MaxFunEvals', 2000);
  refined = zeros(count, 1);
  for i = 1:count
    r = info.xu(1:3, i);
    v = info.xu(4:6, i);
    P = info.Ps(:, :, i);
    A = P(1:3, 1:3);
    assert(min(eig(A)) > info.params.Fclip * info.HBR / 1e3);
    K = P(4:6, 1:3) / A;
    S = P(4:6, 4:6) - K * P(1:3, 4:6);
    W = inv(A);
    angles = [atan2(r(2), r(1)), atan2(hypot(r(1), r(2)), r(3))];
    f = @(x) MD2effectiveFromAzAx(x, info.HBR/1e3, r, v, W, K, S);
    [~, m, status] = fminsearch(f, angles, options);
    assert(status == 1);
    refined(i) = exp(-m/2);
  end
  dlmwrite('refined.dat', refined, 'precision', 17);
end
