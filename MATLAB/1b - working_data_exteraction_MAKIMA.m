%% MyProject: "Beyond Keystroke Metrics: A 3D Motion Capture Framework for Smartphone Typing Kinematics"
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

function run_phone_osc_makima()
%==============================================

% Robust pipeline for phone oscillations
% Gap filling method: MAKIMA (modified Akima cubic Hermite)
%Alireza_Savoj

%% === choose inputs ===
tdfFolder = uigetdir(pwd,'Select folder with .tdf files');
if isequal(tdfFolder,0), error('No folder selected'); end

[ef,ep] = uigetfile('*.xlsx','Select experimental_windows.xlsx');
if isequal(ef,0), error('No Excel selected'); end
winXlsx = fullfile(ep,ef);

%% === settings ===
fBand       = [1 15];    % Hz
welchWinSec = 2;         % s
minWinSec   = 2;         % s
maxGapFrac  = 0.25;      % tolerate up to 25% gaps
makePlots   = false;     % set true to export PNGs

outFolder = fullfile(tdfFolder,'Phone_Oscillation_Results_makima');
if ~exist(outFolder,'dir'), mkdir(outFolder); end

%% === read Excel ===
W = readtable(winXlsx,'FileType','spreadsheet');
need = {'Filename','Typing_Start_Second','Typing_End_Second'};
if ~all(ismember(need, W.Properties.VariableNames))
    error('Excel must have: %s', strjoin(need,', '));
end

W.Filename = string(strtrim(W.Filename));
W.Base     = lower(erase(W.Filename,".tdf"));
W.Typing_Start_Second = str2double(string(W.Typing_Start_Second));
W.Typing_End_Second   = str2double(string(W.Typing_End_Second));

%% === list TDFs and match ===
F = dir(fullfile(tdfFolder,'*.tdf'));
Files = struct2table(F);
Files.name  = string(Files.name);
Files.FPath = string(fullfile(Files.folder, Files.name));
Files.Base  = lower(erase(Files.name,".tdf"));

J = innerjoin(Files(:,["name","FPath","Base"]), ...
              W(:,["Base","Typing_Start_Second","Typing_End_Second"]), ...
              "Keys","Base");

fprintf('Found %d files with windows (out of %d TDFs).\n', height(J), height(Files));

%% === collector ===
results = struct('file',{},'status',{},'note',{}, ...
    'Fs_Hz',{},'window_start_s',{},'window_end_s',{}, ...
    'window_start_fr',{},'window_end_fr',{},'window_frames',{}, ...
    'motion_freq_Hz',{},'motion_rms',{},'motion_ptp',{}, ...
    'tilt_freq_Hz',{},'tilt_rms_rad',{},'tilt_ptp_rad',{});

%% === main loop ===
for i = 1:height(J)
    fname = J.name(i);  fpath = J.FPath(i);
    s0 = J.Typing_Start_Second(i);  s1 = J.Typing_End_Second(i);
    fprintf('\n[%d/%d] %s\n', i, height(J), fname);

    R = emptyRow(fname); R.window_start_s = s0; R.window_end_s = s1;

    try
        if ~isfinite(s0) || ~isfinite(s1)
            R.status="bad_window"; R.note="NaN seconds"; results(end+1)=R; continue
        end

        % ---------- read 3D data ----------
        [Fs, ~, ~, ~, labels, ~, tracks] = tdfReadData3D(char(fpath));
        if isempty(tracks) || size(tracks,2) < 3
            R.status="no_3D_data"; R.note="TDF has no 3D block"; results(end+1)=R; continue
        end
        R.Fs_Hz = Fs;
        N = size(tracks,1);

        % ---------- labels (robust) ----------
        if ischar(labels)
            names = string(strtrim(cellstr(labels)));
        elseif iscell(labels)
            names = string(strtrim(string(labels)));
        elseif isstring(labels)
            names = strtrim(labels);
        else
            R.status="label_type_unknown"; R.note=class(labels); results(end+1)=R; continue
        end

        % ---------- frames (safe) ----------
        f0 = floor(s0*Fs)+1; f1 = floor(s1*Fs);
        f0 = max(1, min(N,f0));
        f1 = max(1, min(N,f1));
        if f1 <= f0
            R.status="bad_window"; R.note=sprintf('start>=end (f0=%d,f1=%d)',f0,f1); results(end+1)=R; continue
        end
        seg = f0:f1; R.window_start_fr=f0; R.window_end_fr=f1; R.window_frames=numel(seg);

        % ---------- marker indices ----------
        iL = find(strcmpi(names,"smartphone-sx"),1);
        iR = find(strcmpi(names,"smartphone-dx"),1);
        if isempty(iL) || isempty(iR)
            R.status="missing_markers"; R.note="Need smartphone-sx & smartphone-dx"; results(end+1)=R; continue
        end

        nCols = size(tracks,2);
        colsL = 3*(iL-1)+(1:3);
        colsR = 3*(iR-1)+(1:3);
        if any(colsL<1 | colsL>nCols) || any(colsR<1 | colsR>nCols)
            R.status="bad_columns"; R.note="marker cols out of range"; results(end+1)=R; continue
        end

        % ---------- slice ----------
        Lw = tracks(seg, colsL);
        Rw = tracks(seg, colsR);

        % ---------- signals ----------
        sig  = 0.5*(sqrt(sum(Lw.^2,2)) + sqrt(sum(Rw.^2,2)));
        vec  = Rw - Lw;
        tilt = atan2(vec(:,3), sqrt(vec(:,1).^2 + vec(:,2).^2));  % rad

        % ---------- gaps ----------
        bad = ~isfinite(sig) | ~isfinite(tilt);
        if mean(bad) > maxGapFrac
            R.status="too_many_gaps"; R.note=sprintf('%.1f%% non-finite',100*mean(bad)); results(end+1)=R; continue
        elseif any(bad)
            sig  = fillmissing(sig,'makima','EndValues','nearest');
            tilt = fillmissing(tilt,'makima','EndValues','nearest');
        end
        if numel(sig)/Fs < minWinSec
            R.status="too_short"; R.note="< minWinSec"; results(end+1)=R; continue
        end

        % ---------- filtering + PSD ----------
        bp = designfilt('bandpassiir','FilterOrder',4, ...
             'HalfPowerFrequency1',fBand(1),'HalfPowerFrequency2',fBand(2), ...
             'SampleRate',Fs);
        sigF  = filtfilt(bp, detrend(sig,'linear'));
        tiltF = filtfilt(bp, detrend(tilt,'linear'));

        nWelch = max(16, round(Fs*welchWinSec));
        [pxx,f]   = pwelch(sigF,  nWelch, [], [], Fs);
        [pxxT,fT] = pwelch(tiltF, nWelch, [], [], Fs);

        R.motion_freq_Hz = pickPeak(f,  pxx,  f>=fBand(1) & f<=fBand(2));
        R.tilt_freq_Hz   = pickPeak(fT, pxxT, fT>=fBand(1) & fT<=fBand(2));
        R.motion_rms     = rms(sigF);
        R.motion_ptp     = prctile(sigF,99)  - prctile(sigF,1);
        R.tilt_rms_rad   = rms(tiltF);
        R.tilt_ptp_rad   = prctile(tiltF,99) - prctile(tiltF,1);
        R.status="ok"; R.note="";

        % ---------- plots ----------
        if makePlots
            fig = figure('Visible','off','Position',[100 100 900 600]);
            subplot(2,1,1); plot((seg-1)/Fs, sigF); grid on
            xlabel('Time (s)'); ylabel('Motion');
            title(sprintf('%s — Motion f0=%.2f Hz', char(fname), R.motion_freq_Hz));
            subplot(2,1,2); plot(f, pxx); xlim([0 20]); xlabel('Hz'); ylabel('PSD'); grid on
            saveas(fig, fullfile(outFolder, sprintf('%s_motion.png', char(fname)))); close(fig);

            fig = figure('Visible','off','Position',[100 100 900 600]);
            subplot(2,1,1); plot((seg-1)/Fs, rad2deg(tiltF)); grid on
            xlabel('Time (s)'); ylabel('Tilt (deg)');
            title(sprintf('%s — Tilt f0=%.2f Hz', char(fname), R.tilt_freq_Hz));
            subplot(2,1,2); plot(fT, pxxT); xlim([0 20]); xlabel('Hz'); ylabel('PSD'); grid on
            saveas(fig, fullfile(outFolder, sprintf('%s_tilt.png', char(fname)))); close(fig);
        end

        results(end+1)=R; %#ok<AGROW>
        fprintf('  DONE: f_motion=%.2f Hz, f_tilt=%.2f Hz\n', R.motion_freq_Hz, R.tilt_freq_Hz);

    catch err
        R.status="error"; R.note=string(err.message);
        results(end+1)=R; %#ok<AGROW>
        fprintf('  ERROR: %s\n', err.message);
    end
end

%% === save ===
summary = struct2table(results);
writetable(summary, fullfile(outFolder,'phone_osc_summary_makima2.csv'));
writetable(summary, fullfile(outFolder,'phone_osc_summary_makima2.xlsx'));
fprintf('\nSaved summary in: %s\n', outFolder);
end

%% ===== helpers =====
function R = emptyRow(fname)
R = struct('file',string(fname),'status',string(missing),'note',string(missing), ...
    'Fs_Hz',NaN,'window_start_s',NaN,'window_end_s',NaN, ...
    'window_start_fr',NaN,'window_end_fr',NaN,'window_frames',NaN, ...
    'motion_freq_Hz',NaN,'motion_rms',NaN,'motion_ptp',NaN, ...
    'tilt_freq_Hz',NaN,'tilt_rms_rad',NaN,'tilt_ptp_rad',NaN);
end

function f0 = pickPeak(f, pxx, mask)
if ~any(mask) || isempty(pxx) || all(~isfinite(pxx)), f0=NaN; return; end
p = pxx; p(~mask)=-inf; [~,i]=max(p);
f0 = f(i); if ~isfinite(p(i)), f0=NaN; end
end
%% License

% This project is licensed under the *GNU General Public License v3.0 (GPL-3.0)*.  
% See the [LICENSE](./LICENSE) file for details.