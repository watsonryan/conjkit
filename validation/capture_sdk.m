%> @file capture_sdk.m
%> @brief Record the pinned CDM reader and either ordinary plane or full analytic calls.
%> @author Watson

%> @brief Capture independently decoded records in the isolated directory prepared by capture.py.
%> @param kind Either plane for the two disk calls, or full for the analytic selector.
function capture_sdk(kind)
    base = fullfile(pwd, 'sdk');
    target = getenv('CONJKIT_CAPTURE');
    data = fullfile(base, 'DataFiles', 'PcTestCaseCDMs');
    pc = fullfile(base, 'DistributedMatlab', 'ProbabilityOfCollision');
    utils = fullfile(base, 'DistributedMatlab', 'Utils');
    reader = fullfile(utils, 'CDMAnalysis');
    rotation = fullfile(utils, 'CovarianceTransformations');
    addpath(data, pc, fullfile(pc, 'Utils'), reader, rotation);
    require_entry('read_cdm', reader);
    require_entry('RIC2ECI', rotation);
    require_entry('FindNearbyCA', fullfile(pc, 'Utils'));
    require_entry('PcCircle', pc);
    if strcmp(kind, 'full')
        require_entry('ConjDecoder', reader);
        require_entry('PcMultiStep', pc);
        require_entry('PcMultiStepWithSDMC', pc);
        require_entry('PcMultiStep_FromCDM', data);
        modes = {'decoded','rawDefault','crossOff','forcedThree'};
    elseif strcmp(kind, 'plane')
        modes = {'decoded','rawPlane','adjustedPlane'};
    else
        error('conjkit:mode','Unknown reference study');
    end

    meta = struct('version',version,'platform',computer,'kind',kind,'packages',ver);
    if exist('OCTAVE_VERSION','builtin')
        meta.engine = 'octave';
        % MATLAB parses both branches and requires identifiers to start with a letter.
        meta.blas = feval('__octave_config_info__','BLAS_LIBS');
    else
        meta.engine = 'matlab';
        meta.blas = version('-blas');
        meta.lapack = version('-lapack');
        meta.release = version('-release');
        meta.threads = maxNumCompThreads;
    end
    meta.mkl = getenv('MKL_ENABLE_INSTRUCTIONS');
    save(fullfile(target, 'environment.mat'), 'meta', 'modes', '-v7');
    runtime = fopen(fullfile(target, 'runtime.txt'),'wt');
    fprintf(runtime,'%s\n%s\n%s\n%s\n',meta.engine,meta.version,meta.platform,meta.blas);
    fclose(runtime);
    list = fopen('cases.txt','rt');
    closeList = onCleanup(@() fclose(list));
    log = fopen(fullfile(target,'calls.txt'),'wt');
    closeLog = onCleanup(@() fclose(log));
    for row = 2:54
        key = fgetl(list);
        file = fullfile(data, [key '.cdm']);
        fid = fopen(file,'rb');
        raw = fread(fid, Inf, '*uint8');
        fclose(fid);
        rec = struct('sheet_row',row,'id',key,'cdmBytes',raw);
        stem = fullfile(target, key);
        out = fopen([stem '.tsv'],'wt');
        closeOut = onCleanup(@() fclose(out));
        fprintf(out, 'mode\tstatus\tfield\trow\tcolumn\ttype\tvalue\n');
        for j = 1:length(modes)
            mode = modes{j};
            item = invoke_call(kind, mode, file, rec);
            rec.(mode) = item;
            fprintf(out, '%s\t%s\t-\t-\t-\t-\t-\n', mode, item.status);
            if strcmp(item.status, 'returned')
                emit(out, mode, '', item);
            end
            detail = '';
            if isfield(item,'errorMessage')
                detail = [item.errorId ' ' item.errorMessage];
            elseif isfield(item,'out') && isfield(item.out, 'PcMethod')
                detail = char(item.out.PcMethod);
            end
            fprintf(log, '%d\t%s\t%s\t%s\n', row, mode, item.status, regexprep(detail,'[\r\n\t]+',' '));
        end
        if ~isempty(ferror(out))
            error('conjkit:output','Writing case trace failed');
        end
        clear closeOut
        save([stem '.mat'], 'rec','-v7');
    end
end

%> @brief Reject a missing or shadowed reference entry point.
%> @param name Function name without extension.
%> @param folder Expected directory of the pinned file.
function require_entry(name, folder)
    if ~strcmp(which(name), fullfile(folder,[name '.m']))
        error('conjkit:source','Unexpected source for %s',name);
    end
end

%> @brief Issue one independent call and retain its warnings or exception details.
%> @param kind Plane or full study.
%> @param mode Name of the individual operation in the trace.
%> @param file Path of the original message.
%> @param rec Earlier results for this case, including any decoder failure.
%> @return Structure containing status and any available diagnostic fields.
function item = invoke_call(kind, mode, file, rec)
    item = struct('status','returned');
    lastwarn('','');
    try
        if strcmp(mode,'decoded')
            if strcmp(kind,'plane')
                [item.inputs,item.C1,item.C2] = plane_inputs(file);
            else
                [item.r1,item.v1,item.C1,item.r2,item.v2,item.C2,item.HBR,item.params] = ConjDecoder(file);
            end
        elseif strcmp(mode,'forcedThree')
            % Exactly three outputs request analytic stages and leave Monte Carlo disabled.
            [item.Pc2D,item.Nc2D,item.Nc3D] = PcMultiStep_FromCDM(file);
        elseif ~strcmp(rec.decoded.status,'returned')
            item.status = 'skipped_decode_failed';
        elseif strcmp(kind,'plane')
            item = plane_stage(rec.decoded, strcmp(mode,'adjustedPlane'));
        else
            d = rec.decoded;
            item.params = d.params;
            if strcmp(mode,'crossOff')
                item.params.apply_covXcorr_corrections = false;
            end
            [item.Pc,item.out] = PcMultiStep(d.r1,d.v1,d.C1,d.r2,d.v2,d.C2,d.HBR,item.params);
        end
    catch failure
        item.status = 'exception';
        item.errorId = failure.identifier;
        item.errorMessage = failure.message;
        item.errorStack = failure.stack;
    end
    [item.warningMessage,item.warningId] = lastwarn;
end

%> @brief Read unmodified CDMs directly and rotate complete six-component RTN errors.
%> @param file Original EME2000 fixture path.
%> @return The 25 plane inputs in SI units and both inertial position blocks in m².
function [values,A,B] = plane_inputs(file)
    [head,objects,status] = read_cdm(file,true);
    if status ~= 0 || numel(objects) ~= 2 || ~(head.HBR > 0)
        error('conjkit:decode','Missing radius or invalid CDM');
    end
    values = head.HBR;
    labels = {'R','T','N','RDOT','TDOT','NDOT'};
    for k = 1:2
        body = objects(k);
        if ~strcmp(body.REF_FRAME,'EME2000')
            error('conjkit:frame','Expected EME2000');
        end
        r = 1000 * [body.X body.Y body.Z];
        v = 1000 * [body.X_DOT body.Y_DOT body.Z_DOT];
        block = zeros(6);
        for i = 1:6
            for j = 1:i
                block(i,j) = body.(['C' labels{i} '_' labels{j}]);
                block(j,i) = block(i,j);
            end
        end
        values = [values r v block(1,1) block(2,1:2) block(3,1:3)];
        inertial = RIC2ECI(block,r,v);
        if k == 1
            A = inertial(1:3,1:3);
        else
            B = inertial(1:3,1:3);
        end
    end
    if numel(values) ~= 25 || ~all(isfinite(values)) || ~all(isfinite([A(:);B(:)]))
        error('conjkit:inputs','Incomplete plane inputs');
    end
end

%> @brief Execute one ordinary disk calculation with optional time correction.
%> @param d Independent CDM inputs and the two inertial covariance blocks.
%> @param adjusted True to correct the absolute states before the disk call.
%> @return Plane intermediates, branch flags and disk probability.
function stage = plane_stage(d, adjusted)
    a = d.inputs(2:7)';
    b = d.inputs(14:19)';
    offset = 0;
    if adjusted
        [offset,a,b] = FindNearbyCA(a,b);
    end
    [mass,info] = PcCircle(a(1:3)',a(4:6)',d.C1,b(1:3)',b(4:6)',d.C2,d.inputs(1));
    if ~isfinite(mass) || mass < 0 || mass > 1
        error('conjkit:disk','Invalid probability returned');
    end
    stage = struct('status','returned','offset_s',offset,'r1',a(1:3)','r2',b(1:3)');
    names = {'xhat','yhat','zhat','Amat','EigL1','EigL2','xm','zm','sx','sz','IsPosDef','IsRemediated'};
    for i = 1:length(names)
        stage.(names{i}) = info.(names{i});
    end
    % This predicate is derived from the input of the pinned 2x2 eigensolver.
    m = info.Amat;
    product = m(1)*m(3);
    stage.eigenFallback = (m(2) ~= 0 && abs(m(2)) < 1e-2) || ...
                          (m(2)^2 ~= 0 && product - m(2)^2 == product);
    stage.Pc = mass;
end

%> @brief Preserve exact real binary64 and logical scalars from nested result fields.
%> @param stream Open TSV file for one case.
%> @param mode Operation producing these fields.
%> @param prefix Parent field path including any trailing separator.
%> @param object Scalar result structure.
function emit(stream, mode, prefix, object)
    keys = fieldnames(object);
    for k = 1:length(keys)
        name = keys{k};
        label = [prefix name];
        data = object.(name);
        if isstruct(data) && isscalar(data)
            emit(stream,mode,[label '.'],data);
        elseif (isa(data,'double') || islogical(data)) && isreal(data) && ismatrix(data)
            for index = 1:numel(data)
                [row,column] = ind2sub(size(data),index);
                if islogical(data)
                    payload = sprintf('%d',data(index));
                else
                    payload = num2hex(data(index));
                end
                fprintf(stream,'%s\treturned\t%s\t%d\t%d\t%s\t%s\n', ...
                    mode,label,row,column,class(data),payload);
            end
        end
    end
end
