%% MyProject: Beyond Keystroke Metrics: A 3D Motion Capture Framework for Smartphone Typing Kinematics
% Copyright (C) 2026 Author(s)
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.

% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
% GNU General Public License for more details.

% You should have received a copy of the GNU General Public License
% along with this program. If not, see <https://www.gnu.org/licenses/>.

% This document contans the statistical anayses that work on the PCA, LDA, and 
% Random Forest, in the document will also be the necessary 
% code for figures and relevant statistics.

function analyze_gap_stats()
% ============================================================
% Analyze missing-data (gaps) per window AND per file (overall)
% BEFORE interpolation. Robust to mixed data types in tables.
%
% Outputs (saved in <TDF folder>\Gap_Statistics):
%   - GapStats_perWindow.(csv|xlsx)
%   - GapStats_perFile.(csv|xlsx)
%   - GapStats_summary.(csv|xlsx)
%   - (Optional) PNG histograms if makePlots=true
% Alireza_savoj
% ============================================================

%% === choose inputs ===
tdfFolder = uigetdir(pwd,'Select folder with .tdf files');
if isequal(tdfFolder,0), error('No folder selected'); end

[ef,ep] = uigetfile('*.xlsx','Select experimental_windows.xlsx');
if isequal(ef,0), error('No Excel selected'); end
winXlsx = fullfile(ep,ef);

%% === settings ===
makePlots    = true;      % set false to skip plots
minWinSec    = 2;         % windows shorter than this are labeled too_short
markersLeft  = "smartphone-sx";
markersRight = "smartphone-dx";

% (optional) BTS toolbox path (EDIT if needed)
toolboxPath = 'C:\Users\alisa\Desktop\funzioniToolboxBTS';
if isfolder(toolboxPath), addpath(genpath(toolboxPath)); rehash toolboxcache; end
assert(exist('tdfReadData3D','file')==2, ...
  'Missing dependency: tdfReadData3D. Add BTS toolbox to MATLAB path.');

outFolder = fullfile(tdfFolder,'Gap_Statistics');
if ~exist(outFolder,'dir'), mkdir(outFolder); end

%% === read Excel (stable strings) ===
W = readtable(winXlsx,'FileType','spreadsheet','TextType','string');
need = {'Filename','Typing_Start_Second','Typing_End_Second'};
if ~all(ismember(need, W.Properties.VariableNames))
    error('Excel must have: %s', strjoin(need,', '));
end
W.Filename = strtrim(W.Filename);
W.Base     = lower(erase(W.Filename,".tdf"));
W.Typing_Start_Second = str2double(string(W.Typing_Start_Second));
W.Typing_End_Second   = str2double(string(W.Typing_End_Second));

%% === list TDFs and match (stable strings) ===
F = dir(fullfile(tdfFolder,'*.tdf'));
Files = struct2table(F);
Files.name  = string(Files.name);
Files.FPath = string(fullfile(Files.folder, Files.name));
Files.Base  = lower(erase(Files.name,".tdf"));

% optional normalization
W.Base     = string(replace(W.Base,     ["-"," "], ""));
Files.Base = string(replace(Files.Base, ["-"," "], ""));

J = innerjoin(Files(:,["name","FPath","Base"]), ...
              W(:,["Base","Typing_Start_Second","Typing_End_Second"]), ...
              "Keys","Base");

fprintf('Found %d files with windows (out of %d TDFs).\n', height(J), height(Files));

%% === collector (per window) ===
T = table('Size',[0 18], 'VariableTypes', ...
    {'string','string','double','double','double','double','double','double', ...
     'double','double','double','double','double','double','double','double','double','string'}, ...
    'VariableNames', ...
    {'file','status','Fs_Hz','win_start_s','win_end_s','win_frames','win_seconds', ...
     'gap_frames','gap_frac','gap_seconds','num_gaps','longest_gap_frames', ...
     'longest_gap_seconds','median_gap_frames','p95_gap_frames', ...
     'sig_bad_frames','tilt_bad_frames','note'});

%% === main loop ===
for i = 1:height(J)
    fname = J.name(i);  fpath = J.FPath(i);
    s0 = J.Typing_Start_Second(i);  s1 = J.Typing_End_Second(i);
    fprintf('\n[%d/%d] %s\n', i, height(J), fname);

    row = cell2table(cell(1,width(T)),'VariableNames',T.Properties.VariableNames);
    row.file = fname; row.status = "init"; row.note = "";

    try
        if ~isfinite_local(s0) || ~isfinite_local(s1)
            row.status="bad_window"; row.note="NaN seconds"; T=[T;row]; continue
        end

        % ---- read 3D data ----
        [Fs, ~, ~, ~, labels, ~, tracks] = tdfReadData3D(char(fpath));
        if isempty(tracks) || size(tracks,2) < 3
            row.status="no_3D_data"; row.note="TDF has no 3D block"; T=[T;row]; continue
        end
        row.Fs_Hz = Fs;  N = size(tracks,1);

        % ---- labels to string ----
        if ischar(labels)
            names = string(strtrim(cellstr(labels)));
        elseif iscell(labels)
            names = string(strtrim(string(labels)));
        elseif isstring(labels)
            names = strtrim(labels);
        else
            row.status="label_type_unknown"; row.note=class(labels); T=[T;row]; continue
        end

        % ---- frames ----
        f0 = floor(s0*Fs)+1; f1 = floor(s1*Fs);
        f0 = max(1, min(N,f0));
        f1 = max(1, min(N,f1));
        if f1 <= f0
            row.status="bad_window"; row.note=sprintf('start>=end (f0=%d,f1=%d)',f0,f1); T=[T;row]; continue
        end
        seg = f0:f1;
        row.win_start_s = s0; row.win_end_s = s1;
        row.win_frames  = numel(seg);
        row.win_seconds = numel(seg)/Fs;

        if row.win_seconds < minWinSec
            row.status="too_short"; row.note="< minWinSec"; T=[T;row]; continue
        end

        % ---- marker indices ----
        iL = find(strcmpi(names,markersLeft),1);
        iR = find(strcmpi(names,markersRight),1);
        if isempty(iL) || isempty(iR)
            row.status="missing_markers"; row.note="Need smartphone-sx & smartphone-dx"; T=[T;row]; continue
        end

        nCols = size(tracks,2);
        colsL = 3*(iL-1)+(1:3);
        colsR = 3*(iR-1)+(1:3);
        if any(colsL<1 | colsL>nCols) || any(colsR<1 | colsR>nCols)
            row.status="bad_columns"; row.note="marker cols out of range"; T=[T;row]; continue
        end

        % ---- slice ----
        Lw = tracks(seg, colsL);
        Rw = tracks(seg, colsR);

        % ---- construct signals (raw, no interpolation) ----
        sig_raw  = 0.5*(sqrt(sum(Lw.^2,2)) + sqrt(sum(Rw.^2,2)));
        vec      = Rw - Lw;
        tilt_raw = atan2(vec(:,3), sqrt(vec(:,1).^2 + vec(:,2).^2));  % rad

        % ---- bad masks ----
        sigBad  = ~isfinite_local(sig_raw);
        tiltBad = ~isfinite_local(tilt_raw);
        badAny  = sigBad | tiltBad;

        % ---- gap stats ----
        gap_frames = nnz(badAny);
        gap_frac   = gap_frames / numel(seg);
        gap_seconds= gap_frames / Fs;

        if gap_frames>0
            runs = runLengths(badAny);
            num_gaps = numel(runs);
            longest_gap_frames = max(runs);
            median_gap_frames  = median(runs);
            p95_gap_frames     = prctile(double(runs),95);
        else
            num_gaps = 0;
            longest_gap_frames = 0;
            median_gap_frames  = 0;
            p95_gap_frames     = 0;
        end

        % ---- fill row ----
        row.status               = "ok";
        row.gap_frames           = gap_frames;
        row.gap_frac             = gap_frac;
        row.gap_seconds          = gap_seconds;
        row.num_gaps             = num_gaps;
        row.longest_gap_frames   = longest_gap_frames;
        row.longest_gap_seconds  = longest_gap_frames/Fs;
        row.median_gap_frames    = median_gap_frames;
        row.p95_gap_frames       = p95_gap_frames;
        row.sig_bad_frames       = nnz(sigBad);
        row.tilt_bad_frames      = nnz(tiltBad);

        T = [T; row];

    catch err
        row.status="error"; row.note=string(err.message);
        T=[T;row];
        fprintf('  ERROR: %s\n', err.message);
    end
end

%% === save per-window table ===
writetable(T, fullfile(outFolder,'GapStats_perWindow.csv'));
writetable(T, fullfile(outFolder,'GapStats_perWindow.xlsx'));
fprintf('\nSaved gap stats per window: %s\n', outFolder);

%% --- ensure numeric types for aggregation (robust casting) ---
T.gap_frac            = toDouble(T.gap_frac);
T.win_frames          = toDouble(T.win_frames);
T.gap_frames          = toDouble(T.gap_frames);
T.longest_gap_seconds = toDouble(T.longest_gap_seconds);
T.win_seconds         = toDouble(T.win_seconds);

%% === per-file aggregation (overall gap % per file; frame-weighted) ===
okRows = (T.status=="ok") & ~isnan(T.gap_frac) & ~isinf_local(T.gap_frac);
files  = unique(T.file);

PF = table('Size',[numel(files) 10], 'VariableTypes', ...
    {'string','double','double','double','double','double','double','double','double','double'}, ...
    'VariableNames', ...
    {'file','num_windows','ok_windows','total_win_frames','total_gap_frames', ...
     'overall_gap_frac','overall_gap_pct','mean_gap_frac','median_gap_frac','max_longest_gap_seconds'});

for k = 0:numel(files)-1
    f = files(k+1);
    idx_all = (T.file==f);
    idx_ok  = idx_all & okRows;

    num_windows  = nnz(idx_all);
    ok_windows   = nnz(idx_ok);

    total_win_frames = sum(T.win_frames(idx_ok),'omitnan');
    total_gap_frames = sum(T.gap_frames(idx_ok),'omitnan');

    if total_win_frames>0
        overall_gap_frac = total_gap_frames / total_win_frames;   % frame-weighted (handles mixed Fs)
    else
        overall_gap_frac = NaN;
    end

    mean_gap_frac   = mean(T.gap_frac(idx_ok),'omitnan');        % unweighted
    median_gap_frac = median(T.gap_frac(idx_ok),'omitnan');
    max_longest_gap_seconds = max(T.longest_gap_seconds(idx_ok),[],'omitnan');

    PF(k+1,:) = {f, num_windows, ok_windows, total_win_frames, total_gap_frames, ...
                 overall_gap_frac, 100*overall_gap_frac, mean_gap_frac, median_gap_frac, max_longest_gap_seconds};
end

writetable(PF, fullfile(outFolder,'GapStats_perFile.csv'));
writetable(PF, fullfile(outFolder,'GapStats_perFile.xlsx'));

%% === summary overview (global) ===
okWinMask = (T.status=="ok") & ~isnan(T.gap_frac) & ~isinf_local(T.gap_frac);
totWin   = height(T);
okWin    = nnz(okWinMask);
excluded = totWin - okWin;

summary = table;
summary.total_windows         = toDouble(totWin);
summary.ok_windows            = toDouble(okWin);
summary.excluded_windows      = toDouble(excluded);
summary.mean_gap_frac_ok      = mean(T.gap_frac(okWinMask),'omitnan');
summary.median_gap_frac_ok    = median(T.gap_frac(okWinMask),'omitnan');
summary.p95_gap_frac_ok       = prctile(T.gap_frac(okWinMask),95);
summary.mean_longest_gap_s_ok = mean(T.longest_gap_seconds(okWinMask),'omitnan');
summary.p95_longest_gap_s_ok  = prctile(T.longest_gap_seconds(okWinMask),95);

writetable(summary, fullfile(outFolder,'GapStats_summary.csv'));
writetable(summary, fullfile(outFolder,'GapStats_summary.xlsx'));

%% === optional plots ===
if makePlots && okWin>0
    fig1 = figure('Visible','off','Position',[100 100 800 500]);
    histogram(T.gap_frac(okWinMask), 30); grid on
    xlabel('Gap fraction per window'); ylabel('Count');
    title('Distribution of gap fraction (OK windows)');
    saveas(fig1, fullfile(outFolder,'hist_gap_fraction_per_window.png')); close(fig1);

    fig2 = figure('Visible','off','Position',[100 100 800 500]);
    histogram(T.longest_gap_seconds(okWinMask), 30); grid on
    xlabel('Longest gap (s)'); ylabel('Count');
    title('Distribution of longest gap duration (OK windows)');
    saveas(fig2, fullfile(outFolder,'hist_longest_gap_seconds_per_window.png')); close(fig2);
end

fprintf('All gap stats saved in: %s\n', outFolder);
end  % ===== END main =====


% ===== helper: run-lengths of TRUE values =====
function runs = runLengths(bools)
% returns lengths of contiguous TRUE runs in a logical vector
if isempty(bools)
    runs = [];
    return;
end
d = diff([false; logical(bools(:)); false]);
startIdx = find(d==1);
endIdx   = find(d==-1)-1;
runs = endIdx - startIdx + 1;
end

% ===== helper: robust numeric cast =====
function y = toDouble(x)
% cast to double, handling string/cell/numeric
if isnumeric(x)
    y = double(x);
else
    y = str2double(string(x));
end
end

% ===== helper: finite checks without depending on isfinite() shadowing =====
function tf = isfinite_local(x)
tf = ~isnan(x) & ~isinf_local(x);
end

function tf = isinf_local(x)
% robust isinf that tolerates non-double inputs
if ~isnumeric(x)
    x = str2double(string(x));
end
tf = isinf(x);
end

%% License
% This project is licensed under the *GNU General Public License v3.0 (GPL-3.0)*.  
% See the [LICENSE](./LICENSE) file for details.
