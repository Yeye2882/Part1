%% 计算一个 session 的 ΔF/F₀
% 依次选择 neuron、分块背景和 EEG 文件。假设成像与 EEG 覆盖同一时段。
% 分块 SVD 背景的时间中位数作为 F0，结果以 neuron_dff 为前缀保存到当前目录。
[fileName, folderPath] = uigetfile('*.mat', '选择包含 neuron 的 MAT 文件');
if isequal(fileName,0), return; end
neuronMat = matfile(fullfile(folderPath, fileName));
requireVariable(neuronMat,'neuron','所选 MAT 文件中没有 neuron 变量。');
neuron = neuronMat.neuron;

[fileName, folderPath] = uigetfile('*.mat', '请选择分块 MAT 文件');
if isequal(fileName,0), return; end
blockMat = matfile(fullfile(folderPath, fileName));
requireVariable(blockMat,'patch_pos','所选分块 MAT 文件中没有 patch_pos 变量。');
neuron.P.mat_data = blockMat;

% 选择与成像记录对应的 EEG 文件（EEG 采样率为 1000 Hz）。
[fileName, folderPath] = uigetfile('*.mat', '请选择 EEG MAT 文件', folderPath);
if isequal(fileName,0), return; end
eegMat = matfile(fullfile(folderPath, fileName));
requireVariable(eegMat,'EEG','所选 MAT 文件中没有 EEG 变量。');
eeg = eegMat.EEG;

% frame_range = [首帧, 末帧]，首尾帧都计入。
frameRange = neuron.frame_range;
nFrames = double(frameRange(2)) - double(frameRange(1)) + 1;
Fs = 1000 * nFrames / numel(eeg);  % Hz

[dff,F0,fig,excluded] = plot_cnmfe_dff_svd(neuron,Fs,'OutputPrefix','neuron_dff');

function requireVariable(mat,name,message)
if ~ismember(name,who(mat))
    error(message);
end
end
