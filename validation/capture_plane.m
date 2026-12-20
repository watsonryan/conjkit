%> @file capture_plane.m
%> @brief Capture the pinned CARA plane functions under an independent execution engine.
%> @author Watson

%> @brief Run the adjusted and unadjusted planar calculations on decoded fixture inputs.
%> @param root Trusted external CARA checkout at the pin recorded by the Python verifier.
%> @param input Little-endian matrix from plane_inputs.py, one 26-double record per case.
%> @param output New result directory, created only after the cases finish.
function capture_plane(root, input, output)
    if exist(output, 'dir') || exist(output, 'file')
        error('Output path already exists');
    end
    fid = fopen(input, 'rb', 'ieee-le');
    if fid < 0
        error('Cannot read fixture matrix');
    end
    closeInput = onCleanup(@() fclose(fid));
    bytes = fread(fid, Inf, '*uint8');
    if numel(bytes) ~= 53*26*8
        error('Expected exactly 53 input records');
    end
    frewind(fid);
    cases = fread(fid, [26, 53], 'double');
    if ~isequal(cases(1,:), 2:54) || ~all(isfinite(cases(:)))
        error('Invalid fixture values or row order');
    end
    initial = path;
    restorePath = onCleanup(@() path(initial));
    dist = fullfile(root, 'DistributedMatlab');
    pc = fullfile(dist, 'ProbabilityOfCollision');
    addpath(pc, fullfile(pc, 'Utils'), fullfile(dist, 'Utils', 'CovarianceTransformations'));
    engine = version;
    platform = computer;
    for i = 1:53
        data = cases(:,i);
        radius = data(2);
        a = data(3:8);
        b = data(15:20);
        ca = rotate_block(data(9:14), a);
        cb = rotate_block(data(21:26), b);
        [dt, x, y] = FindNearbyCA(a, b);
        [raw, rawInfo] = PcCircle(a(1:3)', a(4:6)', ca, b(1:3)', b(4:6)', cb, radius);
        [adjusted, info] = PcCircle(x(1:3)', x(4:6)', ca, y(1:3)', y(4:6)', cb, radius);
        if ~isfinite(adjusted) || ~isfinite(raw)
            error('Nonfinite output at spreadsheet row %d', data(1));
        end
        records(i) = struct('row',data(1),'offset_s',dt,'primary',x,'secondary',y, ...
            'cov1',ca,'cov2',cb,'raw',raw,'rawInfo',rawInfo,'adjusted',adjusted,'info',info);
    end
    mkdir(output);
    save(fullfile(output, 'plane.mat'), 'engine', 'platform', 'cases', 'records', '-v7');
    out = fopen(fullfile(output, 'plane.csv'), 'wt');
    if out < 0
        error('Cannot create output table');
    end
    closeOutput = onCleanup(@() fclose(out));
    fprintf(out,'sheet_row,offset_s,raw,disk,xm,zm,sx,sz,remediated\n');
    for record = records
        z = record.info;
        fprintf(out, '%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n', ...
            record.row, record.offset_s, record.raw, record.adjusted, ...
            z.xm, z.zm, z.sx, z.sz, z.IsRemediated);
    end
end

%> @brief Rotate an RTN position block at its original epoch using the reference function.
%> @param t Six lower triangle entries in row order, in square meters.
%> @param state Cartesian position and velocity in SI.
%> @return Inertial position covariance before any time adjustment.
function c = rotate_block(t, state)
    matrix = [t(1) t(2) t(4); t(2) t(3) t(5); t(4) t(5) t(6)];
    c = RIC2ECI(matrix, state(1:3), state(4:6));
end
