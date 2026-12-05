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

%% Extend DFA dataset with engineered features
% Input: dfa_aggregated_all.csv
% Output: dfa_aggregated_extended.csv
% The script summarizes data for mostly PCA use
% Alireza_savoj

% 1) Load aggregated data
[fn, fp] = uigetfile({'*.csv','CSV files (*.csv)'}, 'Select dfa_aggregated_all.csv');
if isequal(fn,0), error('No file selected'); end
fname = fullfile(fp, fn);
Agg = readtable(fname, 'VariableNamingRule','preserve');

% 2) Define base features
features = {'motion_freq_Hz','motion_rms','motion_ptp', ...
            'tilt_freq_Hz','tilt_rms_rad','tilt_ptp_rad'};

% 3) Add range (max - min) for each feature
for k = 1:numel(features)
    f = features{k};
    maxVar = "max_" + f;
    minVar = "min_" + f;
    rangeVar = "range_" + f;
    if all(ismember([maxVar minVar], Agg.Properties.VariableNames))
        Agg.(rangeVar) = Agg.(maxVar) - Agg.(minVar);
    end
end

% 4) Add Coefficient of Variation (sd / mean) for each feature
for k = 1:numel(features)
    f = features{k};
    mVar = "m_" + f;
    sdVar = "sd_" + f;
    cvVar = "cv_" + f;
    if all(ismember([mVar sdVar], Agg.Properties.VariableNames))
        Agg.(cvVar) = Agg.(sdVar) ./ Agg.(mVar);
    end
end

% 5) Add ratios between motion and tilt
% Frequency ratio
if all(ismember({'m_motion_freq_Hz','m_tilt_freq_Hz'}, Agg.Properties.VariableNames))
    Agg.motion_tilt_freq_ratio = Agg.m_motion_freq_Hz ./ Agg.m_tilt_freq_Hz;
end
% RMS ratio
if all(ismember({'m_motion_rms','m_tilt_rms_rad'}, Agg.Properties.VariableNames))
    Agg.motion_tilt_rms_ratio = Agg.m_motion_rms ./ Agg.m_tilt_rms_rad;
end
% PTP ratio
if all(ismember({'m_motion_ptp','m_tilt_ptp_rad'}, Agg.Properties.VariableNames))
    Agg.motion_tilt_ptp_ratio = Agg.m_motion_ptp ./ Agg.m_tilt_ptp_rad;
end

% 6) Save extended dataset
outname = fullfile(fp, 'dfa_aggregated_extended.csv');
writetable(Agg, outname);
fprintf(' Extended DFA dataset saved: %s\n', outname);

%% License
% This project is licensed under the *GNU General Public License v3.0 (GPL-3.0)*.  
% See the [LICENSE](./LICENSE) file for details.
