function fit_qmrlab(outdir, qmrlab)
% SIR qMT's stage 2 against qMRLab (docs/validation.md, "SIR qMT against qMRLab"): qMRLab's
% qmt_sirfse fits of simulate.jl's data, its settings matched to EQUIP's (below). In MATLAB, with
% the Optimization Toolbox, or in Octave, with the optim package; QMRLAB is qMRLab's folder
% (v3.0.0):
%   matlab -batch "addpath('bench/validation/sir'); fit_qmrlab('OUTDIR', 'QMRLAB')"
%   octave --no-gui --eval "addpath('bench/validation/sir'); fit_qmrlab('OUTDIR', 'QMRLAB')"
% Writes, for each fit (sir4, sir16) and noise (gaussian, rician), qmrlab_NAME_NOISE.f64,
% Float64, voxels x 6, column-major: PSR (qMRLab's F), R1f, Sf, M0f, kmf (qMRLab's kr) and the
% residual sum of squares; and qmrlab_timings.csv and qmrlab_versions.txt.

addpath(genpath(qmrlab));
isoctave = exist('OCTAVE_VERSION', 'builtin') > 0;
if isoctave
    pkg load optim
    warning('off', 'all');          % Octave's notes on qMRLab's MATLAB-only code
end
here = cd(qmrlab);                  % qMRLab reads its version.txt from the current folder
Model = qmt_sirfse;
cd(here);

timings = fopen(fullfile(outdir, 'qmrlab_timings.csv'), 'w');
fprintf(timings, 'fit,noise,voxels,seconds\n');
for name = {'sir4', 'sir16'}
    name = name{1};
    prot = dlmread(fullfile(outdir, [name '_protocol.csv']), ',', 1, 0);    % TI, TD (s)
    s = dlmread(fullfile(outdir, [name '_settings.csv']), ',', 1, 0);
    kmffree = s(1); kmf = s(2); kmflower = s(3); Sm = s(4); Sflower = s(5);

    % EQUIP's settings. R1r = R1f, Sr fixed: qMRLab's defaults, Sr at EQUIP's Sm. kr fixed at
    % EQUIP's kmf or estimated (from qMRLab's own start) with EQUIP's lower bound: towards
    % qMRLab's, 1e-4, PSR stops mattering and a fit can stall there. Sf's lower bound EQUIP's:
    % qMRLab's, -1, is the truth here, and half the fits would end on it. The other bounds
    % differ only far from the truth (qMRLab's F at least 1e-4, kr at most 100, M0f at most
    % twice the largest value).
    Model.Prot.MTdata.Mat = prot;
    assert(Model.options.fittingconstraints_FixR1rR1f);
    Model.st(6) = Sm;
    Model.fx(6) = true;
    Model.fx(2) = ~kmffree;
    if kmffree
        Model.lb(2) = kmflower;
    else
        Model.st(2) = kmf;
    end
    Model.lb(5) = Sflower;

    for noise = {'gaussian', 'rician'}
        noise = noise{1};
        fid = fopen(fullfile(outdir, [name '_' noise '.f64']), 'r');
        Y = reshape(fread(fid, Inf, 'double'), [], size(prot, 1));
        fclose(fid);
        X = zeros(size(Y, 1), 6);
        t = tic;
        for v = 1:size(Y, 1)
            r = Model.fit(struct('MTdata', Y(v, :)'));
            X(v, :) = [r.F, r.R1f, r.Sf, r.M0f, r.kr, r.resnorm];
        end
        seconds = toc(t);
        fid = fopen(fullfile(outdir, ['qmrlab_' name '_' noise '.f64']), 'w');
        fwrite(fid, X, 'double');
        fclose(fid);
        fprintf(timings, '%s,%s,%d,%.3f\n', name, noise, size(Y, 1), seconds);
        fprintf('%s, %s: %d voxels, %.1f s\n', name, noise, size(Y, 1), seconds);
    end
end
fclose(timings);

if isoctave
    p = pkg('list', 'optim');
    platform = sprintf('Octave %s, optim %s', OCTAVE_VERSION, p{1}.version);
else
    v = ver('optim');
    platform = sprintf('MATLAB %s, Optimization Toolbox %s', version, v.Version);
end
fid = fopen(fullfile(outdir, 'qmrlab_versions.txt'), 'w');
fprintf(fid, 'qMRLab %s\n%s\n', strtrim(fileread(fullfile(qmrlab, 'version.txt'))), platform);
fclose(fid);
end
