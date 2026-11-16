%% Demo Code for calculating the ER signature pattern expression
%% Set-up paths & Load subject list
clear all;clc
data_path = ''; 
sig_path = '';

% Read subject id
df_ds = readtable("");

sublist = struct();
for i = 1:numel(study)
    study_id = study{i};
    sublist.(study_id) = unique(df_ds.sub(strcmp(df_ds.study,study_id)));
end

%% Load ER signature
reap_sig=fmri_data([sig_path,'NERS_R.nii']); 

%% Load contrast images for LOOK & REAP
% Loop studies
conditions = {'LookNeg', 'RegNeg'};
for i = 1:length(study)
    study_id = study{i};
    % Make sure sublist is a cell array of character vectors
    sublist_study = cellstr(sublist.(study_id));
    % Loop conditions
    for c = 1:length(conditions)
        cond = conditions{c};
        con_files = cell(length(sublist_study), 1);
        % Loop sublist
        for s = 1:length(sublist_study)
            sub = sublist_study{s}; 
            con_files{s} = fullfile(data_path, [sub '_' cond '.nii']);
            
            if ~exist(con_files{s}, 'file')
                error('File not found: %s', con_files{s});
            end
        end
        
        % Load all subject maps in the exact order of sublist
        con_map.(study_id).(cond) = fmri_data(con_files);
    
    end

end


%% Calculate PES
%  Here we compute pattern expression values by taking the dot products of
%  the ER signature and single-subject condition contrast map
%  images. Contrast images are first rescaled using l2-norm, then 
%  resampled onto the same image space as the signature.
for i = 1:length(study)
    study_id = study{i};
    for c = 1:length(conditions)
        cond = conditions{c};
        con_map_rescale.(study_id).(cond) = rescale(con_map.(study_id).(cond), 'l2norm_images');
        if compare_space(con_map_rescale.(study_id).(cond), reap_sig) == 1
           con_map_rescale.(study_id).(cond) = resample_space(con_map_rescale.(study_id).(cond), reap_sig);
        end
        PES.(study_id).(cond)=apply_mask(con_map_rescale.(study_id).(cond), reap_sig, 'pattern_expression', 'ignore_missing');
    end
end

for j = 1:numel(conditions)
    cond = conditions{j};
    
    PES.ds_merge.(cond) = vertcat( ...
        PES.AHAB.(cond), ...
        PES.PIP.(cond));
end

%% Calculating ROC and AUC (two-alternative forced-choice[2AFC])

ROC_COLOR=[.90, .33, .05]; %orange
study_id = 'PIP';
a = PES.(study_id).(conditions{2}) ; % cond1, one value per subject
b = PES.(study_id).(conditions{1}) ;  % cond2, one value per subject

% Within-subject AUC (very intuitive)
withinAUC = mean(a > b) + 0.5*mean(a == b);  % ties count as 0.5

%Adjusting dimensions for plots
set(groot, 'DefaultFigureUnits', 'pixels');        % use pixels for position
set(groot, 'DefaultFigurePosition', [100 100 900 800]); % [left bottom width height]

figure;
hold on
x = linspace(0,1,100);
y = x;
chanceline=plot(x, y, '--k', 'LineWidth', 1.5);

ROC_results = roc_plot([PES.(study_id).(conditions{2}); PES.(study_id).(conditions{1})], ...
    [ones(size(PES.(study_id).(conditions{2}),1),1); -ones(size(PES.(study_id).(conditions{1}),1),1)] == 1, 'twochoice', 'nooutput', 'color', ROC_COLOR);
%ROC_results.line_handle(1).LineStyle = '-.';

ROC_handles = ROC_results.line_handle(1);

ax = gca;  % get current axes
ax.FontSize = 24;           % font size for tick label
ax.LineWidth = 2;   % thicker axes
ax.FontSize = 24;           % font size for tick labels
xlabel('(1 - Specificity)', 'FontSize', 24);
ylabel('Sensitivity', 'FontSize', 24);

auc_val = ROC_results.AUC;

ax = gca;

saveas(gcf, fullfile('', ['ROC_curve_', study_id,'.png']));


