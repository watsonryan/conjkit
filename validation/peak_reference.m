%> @file peak_reference.m
%> @brief Trace which peak the pinned Hall reduction chooses for each search budget.
%> @author Watson

%> @brief Decode the original CDM and compare default and capped initial extrapolation.
%> @details Run only in the isolated workspace prepared by peak_reference.py.
function peak_reference()
    base = fullfile(pwd, 'sdk', 'DistributedMatlab');
    pc = fullfile(base, 'ProbabilityOfCollision');
    utils = fullfile(base, 'Utils');
    addpath(pc, fullfile(pc, 'Utils'), fullfile(pc, 'Pc3D_Hall_Utils'), ...
            fullfile(utils, 'AugmentedMath'), fullfile(utils, 'OrbitTransformations'), ...
            fullfile(utils, 'CDMAnalysis'), fullfile(utils, 'CovarianceTransformations'));
    [header, bodies, status] = read_cdm('case.cdm', true);
    if status ~= 0 || numel(bodies) ~= 2 || ~(header.HBR > 0)
        error('Invalid CDM');
    end
    [r1, v1, c1] = state(bodies(1));
    [r2, v2, c2] = state(bodies(2));
    args = {r1, v1, c1, r2, v2, c2, header.HBR};
    file = fopen('reference.txt', 'wt');
    if file < 0
        error('Cannot create the observation table');
    end
    closeOutput = onCleanup(@() fclose(file));
    fprintf(file, '%s\n', version);
    [integral, segment] = Pc3D_Hall(args{:});
    if ~segment.converged
        error('Unconverged reference integral');
    end
    fprintf(file, '%.17g %.17g %.17g %.17g %.17g %.17g\n', ...
            integral, segment.Tmin_limit, segment.Tmax_limit, ...
            segment.TaConj, segment.TbConj, segment.TpeakConj);
    samples = fopen('samples.txt', 'wt');
    if samples < 0
        error('Cannot create the diagnostic sample table');
    end
    closeSamples = onCleanup(@() fclose(samples));
    for i = 1:numel(segment.Teph)
        fprintf(samples, 'rate %.17g %.17g\n', segment.Teph(i), segment.Ncdot(i));
    end
    % Zero denotes a call without an options argument. Change only the
    % refinement budget of the preliminary plane applicability calculation.
    for cap = [0, 2, 3, 4, 5]
        call = args;
        if cap > 0
            call{end+1} = struct('MaxRefinements', cap);
        end
        [~, initial] = UsageViolationPc2D(call{:});
        [value, peak] = Pc2D_Hall(call{:});
        if ~initial.Qconverged || ~peak.MD2SearchConvergence || peak.Pcmethod ~= 3
            error('Missing convergence or adaptive angular integral');
        end
        fprintf(file, '%d %.17g %.17g %.17g %.17g\n', cap, initial.TCurvilinear, ...
                peak.TQ0min, peak.SigmaQ0min, value);
        for i = 1:numel(initial.tCurvilinear)
            fprintf(samples, 'search %d %d %.17g %.17g\n', cap, initial.RefinementLevel, ...
                    initial.tCurvilinear(i), initial.QtCurvilinear(i));
        end
    end
end

%> @brief Rotate both RTN covariance blocks and their cross terms at the CDM epoch.
%> @param body Object read by the pinned CDM reader.
%> @return Inertial position, velocity and full state covariance in SI units.
function [r, v, covariance] = state(body)
    if ~strcmp(body.REF_FRAME, 'EME2000')
        error('Unexpected state frame');
    end
    r = 1000 * [body.X; body.Y; body.Z];
    v = 1000 * [body.X_DOT; body.Y_DOT; body.Z_DOT];
    axes = {'R','T','N','RDOT','TDOT','NDOT'};
    rtn = zeros(6);
    for i = 1:6
        for j = 1:i
            rtn(i,j) = body.(['C' axes{i} '_' axes{j}]);
            rtn(j,i) = rtn(i,j);
        end
    end
    covariance = RIC2ECI(rtn, r, v);
end
