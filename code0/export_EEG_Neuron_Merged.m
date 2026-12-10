function figs = export_EEG_Neuron_Merged(dff, neuronFs, neuronStartSec, plotMode, doReview)
% figs = export_EEG_Neuron_Merged() 或 export_EEG_Neuron_Merged(dff,Fs,0)
% 同时导出时按 DFF、Zscore 顺序返回图窗。检查和保存 MAT 始终使用原始 dff。
% 第三个参数为神经元首帧相对 EEG 的秒数，正值代表晚开始。
figs=gobjects(0,1);
%% 用户参数
% 直接运行使用下列默认值，也可传入第 4、5 个参数覆盖。
% 例：export_EEG_Neuron_Merged([],[],[],'both',true)
if nargin<4 || isempty(plotMode)
    plotMode='zscore';   % 'zscore'、'dff' 或 'both'（两种都导出）
end
if nargin<5 || isempty(doReview)
    doReview=false;      % true 进入人工检查，false 仅自动质控
end

accuSleepDir = 'F:\Liulab_XYF\Code\Sleep\SleepAnnotation';   % 改成你的 AccuSleep 文件夹

fs = 1000;

% 导出时间范围，单位：小时
% [] 表示全部；例如 [0.5 0.6] 表示第 30~36 分钟
timeRangeHr = [];

% 输出尺寸与分辨率
widthInch  = 28;
heightInch = 7.2;
dpi        = 600;              % 28 x 7.2 英寸 -> 16800 x 4320 像素；可改 1200

% 频谱亮度：1 为默认；0.8 更亮；1.2 更暗
brightness = 1;

% 若希望自行指定频谱颜色范围，填 [下限 上限]
% 这里使用 AccuSleep 的原始谱值，不是 dB
manualCLim = [];
dffCLim=[];        % 自动估计 ΔF/F₀ 色阶，保留零点
zCLim=[];          % 自动估计 z-score 色阶，保留零点

%% 准备函数
assert(isfolder(accuSleepDir), '请先修改 accuSleepDir。');
addpath(genpath(accuSleepDir));

assert(brightness > 0, 'brightness 必须大于 0。');


% 解析绘图模式与人工检查开关，不再弹窗询问。
switch lower(strtrim(string(plotMode)))
    case "zscore"
        modes={'Zscore'};
    case "dff"
        modes={'DFF'};
    case "both"
        modes={'DFF','Zscore'};
    otherwise
        error('plotMode 请选择 zscore、dff 或 both。');
end
assert(isscalar(doReview) && (islogical(doReview) || (isnumeric(doReview) && ismember(doReview,[0 1]))),'doReview 请设置为 true 或 false。');

% 读取同一 session 的神经元数据。
sessionFolder=uigetdir(pwd,'选择 session 文件夹（同目录自动匹配，缺失时可手选）');
if isequal(sessionFolder,0), return; end
% 一次列出 session 的 MAT 文件，下面三次匹配共用该列表。
entries=dir(sessionFolder);
names={entries(~[entries.isdir]).name};
matNames=names(endsWith(names,'.mat','IgnoreCase',true));
D=struct(); neuronPath='';
if nargin < 2, neuronFs = []; end
if nargin < 1 || isempty(dff)
    neuronPath=matchSessionMat(sessionFolder,matNames,'neuron_dff');
    D = load(neuronPath);
    [~,baseName]=fileparts(neuronPath);
    if ~strcmpi(baseName,'neuron_dff')
        assert(isfield(D,'dff'),'所选 MAT 缺少 dff。');
        assert(~isempty(neuronFs) || (isfield(D,'Fs') && ~isempty(D.Fs)), ...
            '所选 MAT 缺少 Fs，请提供 neuronFs。');
    end
    dff=D.dff;
    if isempty(neuronFs), neuronFs=D.Fs; end
elseif isempty(neuronFs)
    error('直接传入 dff 时，请同时提供 neuronFs。');
end
if nargin<3 || isempty(neuronStartSec)
    neuronStartSec=0;
    if isfield(D,'neuronStartSec') && ~isempty(D.neuronStartSec)
        neuronStartSec=D.neuronStartSec;
    end
end
% 核对采样率、时间偏移和矩阵尺寸。
validateattributes(neuronFs, {'numeric'}, {'real','finite','scalar','positive'});
validateattributes(neuronStartSec, {'numeric'}, {'real','finite','scalar'});
[dff,neuronIDs,skippedNeuronIDs,reviewF0]=screenNeurons(dff,D,doReview);
% 可选人工复核，筛选结果供两种热图共用。
if doReview
    priorReview=struct();
    if isfield(D,'review'), priorReview=D.review; end
    [keep,review,checkedMatPath]=reviewNeurons(dff,neuronIDs,neuronFs, ...
        neuronStartSec,reviewF0,skippedNeuronIDs,sessionFolder,neuronPath,priorReview);
    if isempty(keep), return; end
    skippedNeuronIDs=unique([skippedNeuronIDs neuronIDs(~keep)]);
    neuronIDs=neuronIDs(keep);
    dff=dff(keep,:);
else
    checkedMatPath='';
    review=skippedReview(neuronIDs,skippedNeuronIDs);
end

% 与 plot_cnmfe_dff_svd 一致，第1帧 t=0；不插值、不拉伸至 EEG 长度。
tNeuronSec = neuronStartSec + (0:size(dff,2)-1)/neuronFs;
assert(all(isfinite(tNeuronSec)) && all(diff(tNeuronSec)>0), ...
    '神经元时间轴溢出或不递增，请检查 neuronFs 和 neuronStartSec。');
%% 读取 MAT 文件
eegPath=matchSessionMat(sessionFolder,matNames,'EEG');
labelPath=matchSessionMat(sessionFolder,matNames,'label');
assert(~strcmp(eegPath,labelPath),'EEG 和 label 必须对应两个独立文件。');
EEG = selectVector(eegPath, {'EEG'});
labels = selectVector(labelPath, {'labels','label'});

assert(all(isfinite(EEG)),'EEG 中含有 NaN/Inf。');
assert(all(ismember(labels, 1:4)), ...
    '标签须为 1=REM、2=Wake、3=NREM、4=未标注。');

estimatedEpochSec = numel(EEG) / fs / numel(labels);
epochOptions = [2.5, 5];
[~, epochIdx] = min(abs(epochOptions - estimatedEpochSec));
epochSec = epochOptions(epochIdx);
fprintf('每个标签对应 %.4f s，使用 %.1f s 的 epoch。\n', estimatedEpochSec, epochSec);

%% 按 AccuSleep 计算频谱
fprintf('正在计算 EEG 频谱...\n');

EEG = EEG - mean(EEG);

% 使用原项目的重采样函数，以保持算法一致
eeg128 = standardizeSR(EEG, fs, 128);
clear EEG

[S, ~, F] = createSpectrogram(eeg128, 128, epochSec);
clear eeg128

nEpoch = size(S, 1);

assert(nEpoch >= 2, '记录过短。');

F = F(:);
freqKeep = F <= 30;
F = F(freqKeep);
S = S(:, freqKeep);

% 每个 epoch 的中心时刻
timeHr = ((0:nEpoch-1) + 0.5) * epochSec / 3600;
durationHr = nEpoch * epochSec / 3600;

%% 频谱颜色范围
colorLimits = manualCLim;
if isempty(colorLimits)
    colorLimits = prctile(S(:), [6 98]);
    width = diff(colorLimits);
    if width == 0, width = 1e-6 * max(1,abs(colorLimits(1))); end
    colorLimits(2) = colorLimits(1) + brightness * width;
else
    validateattributes(colorLimits,{'numeric'},{'vector','numel',2,'real','finite','increasing'});
    colorLimits = reshape(colorLimits,1,2);
end

% 双图共用同一频谱，滑块的数据范围只计算一次。
eegValues=S(isfinite(S));
eegRange=colorLimits;
if ~isempty(eegValues), eegRange=[min(eegValues(:)) max(eegValues(:))]; end
clear eegValues

%% 导出范围
if isempty(timeRangeHr)
    timeRangeHr = [0 durationHr];
end

assert(numel(timeRangeHr) == 2 && ...
       all(isfinite(timeRangeHr)) && ...
       timeRangeHr(1) >= 0 && ...
       timeRangeHr(2) <= durationHr && ...
       timeRangeHr(2) > timeRangeHr(1), ...
       'timeRangeHr 必须位于 [0, %.6f] 小时内。', durationHr);

tNeuronHr = tNeuronSec/3600;
if tNeuronHr(end) < timeRangeHr(1) || tNeuronHr(1) > timeRangeHr(2)
    error('神经元与所选 EEG 时间段无重叠，请检查 neuronStartSec 和 neuronFs。');
end
fprintf('EEG 频谱范围：0 ~ %.3f s；神经元帧时间：%.3f ~ %.3f s。\n', ...
    durationHr*3600,tNeuronSec(1),tNeuronSec(end));
if tNeuronHr(1)>timeRangeHr(1) || tNeuronHr(end)<timeRangeHr(2)-1/neuronFs/3600
    warning('神经元未覆盖整个显示时间段；无数据处留白，不拉伸时间。');
end

% 同一组睡眠状态只计算一次起止时刻，绘图时按状态批量填色。
edges=[1; find(diff(labels)~=0)+1; numel(labels)+1];
states=labels(edges(1:end-1));
bounds=(edges-1)*epochSec/3600;
left=max(bounds(1:end-1),timeRangeHr(1));
right=min(bounds(2:end),timeRangeHr(2));
colors=[.47 .67 .19; .14 .20 .57; .996 .758 .039; 0 0 0]; % REM、Wake、NREM对应的颜色REM绿Wake蓝NREM黄

% 两种图共用频谱和筛选结果，第二张沿用第一张确认的 EEG 色阶。
for m=1:numel(modes)
    mode=modes{m};
    %% 创建图窗
    fig = figure('Color', 'w', ...
        'Name', ['State + EEG + Neurons  ' mode], ...
        'NumberTitle', 'off', ...
        'Units', 'inches', ...
        'Position', [0.5 0.5 widthInch heightInch]);

    % 三行图共用左右边界，右侧预留色条位置。
    axState=axes('Parent',fig,'Position',[.06 .84 .90 .12]);
    axEEG=axes('Parent',fig,'Position',[.06 .58 .90 .22]);
    axNeuron=axes('Parent',fig,'Position',[.06 .10 .90 .43]);

    % 各状态只创建一个 patch 对象，未标注区覆盖三行。
    hold(axState,'on');
    for k=1:4
        idx=states==k & right>left;
        if ~any(idx), continue; end
        x=[left(idx) right(idx) right(idx) left(idx)].';
        y=k+[-.5;-.5;.5;.5];
        if k==4, y=[.5;.5;3.5;3.5]; end
        patch(axState,x,repmat(y,1,size(x,2)),colors(k,:),'EdgeColor','none');
    end
    set(axState,'YLim',[.5 3.5],'YTick',1:3,'YTickLabel',{'R','W','N'},'XTick',[]);

    % EEG 保留原 AccuSleep 配色。
    imagesc(axEEG,timeHr,F,S.',colorLimits);
    set(axEEG,'YDir','normal','YLim',[0 30],'YTick',0:10:30,'XTickLabel',[]);
    colormap(axEEG,AccuSleep_colormap());

    [unit,neuronRange]=drawNeuronHeatmap(axNeuron,fig,mode,dff,tNeuronHr, ...
        neuronIDs,skippedNeuronIDs,review,checkedMatPath,dffCLim,zCLim);

    % 统一三个坐标轴的样式和纵轴标签。
    allAxes=[axState axEEG axNeuron];
    set(allAxes,'FontName','Arial','FontSize',11,'TickDir','out','Box','off', ...
        'LineWidth',.8,'TickLabelInterpreter','none','PositionConstraint','innerposition');
    axisNames={'State','EEG (Hz)','Neuron ID'};
    for k=1:3
        ylabel(allAxes(k),axisNames{k},'FontSize',12,'FontWeight','normal', ...
            'Units','normalized','Position',[-.035 .5 0]);
    end
    cb = colorbar(axNeuron);
    set(cb,'Units','normalized','Position',[.95 .10 .009 .43], ...
        'FontName','Arial','FontSize',11);
    cb.Label.String = unit; cb.Label.Interpreter = 'tex';
    % colorbar 创建后重新固定绘图区位置，保证横向严格对齐。
    axNeuron.Position = [0.04 0.10 0.90 0.43];
    xlabel(axNeuron,'Time (hr)','FontName','Arial','FontSize',12);
    linkaxes(allAxes,'x');
    xlim(axNeuron,timeRangeHr);
    drawnow;
    % 统一刻度位置；最下方显示时间文字，上方只保留对应刻度。
    set(axEEG,'XTick',get(axNeuron,'XTick'));

    %% 交互调整色阶
    % 确认后再保存，确保导出的 FIG/PNG/SVG 使用最终选择的色阶。
    shouldExport=adjustColorScales(fig,axEEG,axNeuron,[eegRange;neuronRange],mode);
    if ~isgraphics(fig), return; end
    if ~shouldExport
        figs(end+1,1)=fig; % 返回当前预览，结束所有剩余绘图模式。
        return;
    end
    colorLimits=get(axEEG,'CLim');

    %% 保存
    outDir = fullfile(fileparts(eegPath), 'State_EEG_Neuron_export');
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    name=sprintf('State_EEG_Neuron_%s_%.4f-%.4f_hr',mode,timeRangeHr(1),timeRangeHr(2));
    base = fullfile(outDir, name);

    set(fig, 'PaperUnits', 'inches', ...
        'PaperPosition', [0 0 widthInch heightInch], ...
        'PaperSize', [widthInch heightInch], ...
        'PaperPositionMode', 'manual', ...
        'InvertHardcopy', 'off');

    % FIG 保留数据和图形对象
    savefig(fig, [base '.fig']);

    % PNG：适合直接插入 PowerPoint
    print(fig, [base '.png'], '-dpng', sprintf('-r%d', dpi));

    % SVG：State 和文字为矢量，EEG 为嵌入的频谱图像
    print(fig, [base '.svg'], '-dsvg', '-painters');

    fprintf('\n导出完成，文件夹：\n%s\n', outDir);
    fprintf('频谱颜色范围：[%.6g, %.6g]\n', colorLimits);
    figs(end+1,1)=fig;
end
end


function [dff,neuronIDs,skippedNeuronIDs,reviewF0]=screenNeurons(dff,D,doReview)
% 无效 F0 产生的 NaN 是缺失标记，不能要求整个 dff 都有限。
validateattributes(dff, {'numeric'}, {'real','nonempty','2d'});
dff = double(full(dff));
baseline=[];
% 检查版 dff 的行已删减，使用保存的原 ID 作为纵轴标签。
if isfield(D,'originalNeuronIDs')
    validateattributes(D.originalNeuronIDs,{'numeric'}, ...
        {'vector','integer','positive','numel',size(dff,1)});
    assert(numel(unique(D.originalNeuronIDs))==size(dff,1),'原神经元 ID 不能重复。');
    originalNeuronIDs=reshape(D.originalNeuronIDs,1,[]);
else
    originalNeuronIDs=1:size(dff,1);
end
% 从 MAT 读取时，如保存了 F0，同时屏蔽无效基线对应的整行。
% 不使用 D.ids 重排：此前保存的 dff 包含全部原始行，ids 仅记录绘图选择。
if isfield(D,'F0') && ~isempty(D.F0)
    baseline = D.F0;
    assert(isnumeric(baseline) && isreal(baseline) && ismatrix(baseline) && ...
        size(baseline,1)==size(dff,1) && ...
        (size(baseline,2)==1 || size(baseline,2)==size(dff,2)), ...
        '保存的 F0 应为 神经元数 x 1 或 神经元数 x 帧数。');
    invalidBaseline = any(~isfinite(baseline) | baseline<=0,2);
    if any(invalidBaseline)
        warning('export_AccuSleep_StateEEG:InvalidBaseline', ...
            '以下神经元的 F0 无效，将跳过：%s', ...
            mat2str(originalNeuronIDs(invalidBaseline)));
        dff(invalidBaseline,:) = NaN;
    end
end
% Inf 同样视为缺失，不替换成 0，也不对缺失时间点插值。
validNeuron = any(isfinite(dff),2);
skippedNeuronIDs = originalNeuronIDs(~validNeuron);
if ~isempty(skippedNeuronIDs)
    warning('export_AccuSleep_StateEEG:InvalidNeuron', ...
        '以下神经元整行无有效 DF/F，已跳过；其余保留原编号：%s', ...
        mat2str(skippedNeuronIDs));
end
assert(any(validNeuron), '全部神经元均无有效 DF/F，请检查 F0 或 dff。');
neuronIDs = originalNeuronIDs(validNeuron);
dff = dff(validNeuron,:);
missing = ~isfinite(dff);
if any(missing(:))
    warning('export_AccuSleep_StateEEG:MissingSamples', ...
        '保留的神经元中有 %d 个 NaN/Inf 时间点，将显示为空白。', nnz(missing));
    dff(missing) = NaN;
end
assert(size(dff,2)>=2, 'dff 必须是神经元 x 帧矩阵，至少两帧。');
reviewF0=[];
if doReview && ~isempty(baseline), reviewF0=baseline(validNeuron,:); end
end

function [unit,neuronRange]=drawNeuronHeatmap(axNeuron,fig,mode,dff,tNeuronHr, ...
    neuronIDs,skippedNeuronIDs,review,checkedMatPath,dffCLim,zCLim)
% 只转换绘图数据，检查记录始终保存原始 dff。
if strcmp(mode,'Zscore')
    neuronCLim=zCLim; unit='z-score';
    % 用完整记录计算每行均值和标准差，不因显示时间段改变而重新归一化。
    neuronMean=mean(dff,2,'omitnan');
    neuronStd=std(dff,0,2,'omitnan');
    scale=neuronStd;
    scale(~isfinite(scale) | scale==0)=1;
    activity=(dff-neuronMean)./scale;
    % dff 已保留局部缺失为 NaN；常数行的有效位置经上述计算为 0。
    setappdata(fig,'NeuronZscore',activity);
    setappdata(fig,'NeuronZscoreMean',neuronMean);
    setappdata(fig,'NeuronZscoreStd',neuronStd);
else
    neuronCLim=dffCLim; unit='\Delta F/F_0';
    activity=dff;
end
setappdata(fig,'NeuronReview',review);
setappdata(fig,'CheckedMatPath',checkedMatPath);
% 色阶、滑块和图像透明度共用同一个有效值掩码。
finiteMask=isfinite(activity);
values=activity(finiteMask);
neuronRange=reshape(neuronCLim,1,[]);
if ~isempty(values), neuronRange=[min(values(:)) max(values(:))]; end
% 自动范围取有限值的 1% 和 99% 分位，常量数据也能显示。
if isempty(neuronCLim)
    limits=prctile(values(:),[1 99]);
    % 稀疏活动可能使两端百分位都为零，此时回退到实际极值。
    if ~any(limits), limits=neuronRange; end
    neuronCLim=[min(0,limits(1)) max(0,limits(2))];
    if ~any(neuronCLim), neuronCLim=[-1 1]; end % 全零时用白色显示
end
clear values
validateattributes(neuronCLim,{'numeric'},{'real','finite','numel',2});
assert(neuronCLim(2)>neuronCLim(1),'neuronCLim 必须递增。');
% 显式透明度：缺失点不参与着色；CData 占位值仅用于渲染。
plotData = activity;
plotData(~finiteMask) = 0;
hNeuron = imagesc(axNeuron,tNeuronHr,1:size(dff,1),plotData);
set(hNeuron,'AlphaData',double(finiteMask),'AlphaDataMapping','none');
% FIG 中保留含 NaN 的数据与原始行号，便于追溯。
setappdata(fig,'NeuronDff',dff);
setappdata(fig,'NeuronIDs',neuronIDs);
setappdata(fig,'SkippedNeuronIDs',skippedNeuronIDs);
% 负值用蓝色，零值用白色，正值用暖红色；缺失点透出灰底。
set(axNeuron,'CLim',neuronCLim,'YDir','reverse','Color',[.83 .83 .83], ...
    'YLim',[.5 size(dff,1)+.5]);
colormap(axNeuron,activityMap(neuronCLim));
% 按原始神经元编号标注纵轴。
step = max(1,ceil(size(dff,1)/8));
tickRows = unique([1 step:step:size(dff,1) size(dff,1)]);
set(axNeuron,'YTick',tickRows,'YTickLabel', ...
    arrayfun(@num2str,neuronIDs(tickRows),'UniformOutput',false));
end

function map=activityMap(limits)
% 分别拉伸负值与正值的颜色范围，使不对称色阶下的零点也落在白色。
% 按 MATLAB 的颜色索引定位零值，拖动上下限后重新生成色表。
n=1025;
lo=limits(1); hi=limits(2);
x=linspace(lo,hi,n).';
if lo<0, x(x<0)=x(x<0)/abs(lo); end
if hi>0, x(x>0)=x(x>0)/hi; end
if lo<=0 && hi>=0
    zeroIndex=min(n,1+floor(n*(-lo)/(hi-lo)));
    x(zeroIndex)=0;
end
% 深蓝、浅蓝、白、浅橙、深红。
rgb=[49 82 158; 143 179 219; 255 255 255; 244 174 127; 195 36 10]/255;
map=interp1([-1 -.45 0 .45 1],rgb,x,'linear');
end

% 自动匹配 MAT 文件，找不到唯一结果时手动选择。
function filePath=matchSessionMat(folder,names,keyword)
if strcmp(keyword,'neuron_dff')
    matched=names(strcmpi(names,'neuron_dff.mat') | strcmpi(names,'neuron_dff_checked.mat'));
    if numel(matched)==2
        choice=questdlg('原始版可重新检查全部神经元，检查版仅含上次保留的行。', ...
            '选择神经元数据','原始版','检查版','取消','检查版');
        if strcmp(choice,'原始版'), matched={'neuron_dff.mat'};
        elseif strcmp(choice,'检查版'), matched={'neuron_dff_checked.mat'};
        else, error('已取消选择。'); end
        matched=names(strcmpi(names,matched{1}));
    end
else
    % 优先匹配标准文件名；自定义文件名按关键词查找。
    exact=strcmpi(names,[keyword '.mat']);
    if strcmp(keyword,'label'), exact=exact | strcmpi(names,'labels.mat'); end
    if any(exact)
        matched=names(exact);
    else
        matched=names(contains(names,keyword,'IgnoreCase',true));
    end
end
if numel(matched)==1
    filePath=fullfile(folder,matched{1});
else
    [fn,fp]=uigetfile('*.mat',['请选择 ' keyword ' 文件'],fullfile(folder,'*.mat'));
    if isequal(fn,0), error('已取消选择。'); end
    filePath=fullfile(fp,fn);
end
fprintf('读取 %s\n',filePath);
end

% 优先读取标准变量名，必要时弹窗选择向量。
function v = selectVector(filePath, preferredNames)
[~,base,ext]=fileparts(filePath); fileName=[base ext];
data = load(filePath);
names = fieldnames(data);

% 只接受非空、实数、数值向量
valid = cellfun(@(n) isnumeric(data.(n)) && ...
    isreal(data.(n)) && isvector(data.(n)) && ...
    ~isempty(data.(n)), names);
names = names(valid);

assert(~isempty(names), ...
    '%s 中没有数值向量，请检查 MAT 文件结构。', fileName);

% 多个标准名同时存在时，按调用处列出的顺序选择。
[found,idx]=ismember(lower(string(preferredNames)),lower(string(names)));
if any(found)
    selected=names{idx(find(found,1))};
elseif numel(names)==1
    selected=names{1};
else
    [idx,ok]=listdlg('ListString',names,'SelectionMode','single', ...
        'PromptString',['选择变量：' fileName]);
    if ~ok, error('已取消变量选择。'); end
    selected=names{idx};
end

v = double(data.(selected));
v = v(:);
fprintf('已读取 %s：变量 %s，长度 %d\n', ...
        fileName, selected, numel(v));
end


function shouldExport=adjustColorScales(mainFig, axEEG, axNeuron, dataRange, mode)
% 保留原来的关闭窗口行为：按当前色阶导出。
shouldExport=true;
axesList=[axEEG axNeuron];
initial=[get(axEEG,'CLim');get(axNeuron,'CLim')];
% 滑块覆盖数据极值以及当前色阶。
sliderRange=[min(initial(:,1),dataRange(:,1)), max(initial(:,2),dataRange(:,2))];
% 创建两个独立的色阶调节面板。
win=figure('Name','EEG / Neuron 色阶调整','NumberTitle','off', ...
    'MenuBar','none','ToolBar','none','Resize','off', ...
    'Units','pixels','Position',[150 150 540 410], ...
    'Color',[.96 .96 .96],'CloseRequestFcn',@finish);
movegui(win,'center');
fields=gobjects(2,2); sliders=gobjects(2,2); currentText=gobjects(2,1);
titles={'EEG 频谱',['神经元活动 (' mode ')']};
for k=1:2
    panel=uipanel(win,'Title',titles{k},'Units','pixels', ...
        'Position',[15 225-(k-1)*155 510 145],'FontSize',11);
    currentText(k)=uicontrol(panel,'Style','text','Position',[12 100 480 22], ...
        'HorizontalAlignment','left');
    for j=1:2
        rowY=65-(j-1)*35;
        if j==1, label='下限'; else, label='上限'; end
        uicontrol(panel,'Style','text','String',label, ...
            'Position',[12 rowY 45 22],'HorizontalAlignment','left');
        fields(k,j)=uicontrol(panel,'Style','edit','Position',[60 rowY 125 25], ...
            'BackgroundColor','w','Callback',@(src,~) editValue(src,k,j));
        sliders(k,j)=uicontrol(panel,'Style','slider','Position',[205 rowY 285 23], ...
            'Min',sliderRange(k,1),'Max',sliderRange(k,2), ...
            'Value',initial(k,j),'Callback',@(src,~) slideValue(src,k,j));
    end
    refresh(k);
end
status=uicontrol(win,'Style','text','Position',[15 39 510 25], ...
    'String','实时预览：可导出当前图，或保留预览并结束运行。','HorizontalAlignment','left');
uicontrol(win,'Style','pushbutton','String','恢复初始值', ...
    'Position',[15 8 95 28],'Callback',@resetValues);
uicontrol(win,'Style','pushbutton','String','确认并不导出', ...
    'Position',[270 8 145 28],'Callback',@skipExport);
uicontrol(win,'Style','pushbutton','String','确认并导出', ...
    'Position',[430 8 95 28],'Callback',@finish);
% ContinuousValueChange 使滑块拖动过程中同步刷新，而非仅在松开时刷新。
listeners=cell(2,2);
for k=1:2
    for j=1:2
        listeners{k,j}=addlistener(sliders(k,j),'ContinuousValueChange', ...
            @(src,~) slideValue(src,k,j));
    end
end
setappdata(win,'SliderListeners',listeners);
mainListener=addlistener(mainFig,'ObjectBeingDestroyed',@finish);
uiwait(win);
if isvalid(mainListener), delete(mainListener); end
if isgraphics(win), delete(win); end

    % 检查手动输入并扩展滑块范围。
    function editValue(src,k,j)
        value=str2double(src.String);
        limits=get(axesList(k),'CLim'); limits(j)=value;
        if ~isfinite(value) || limits(1)>=limits(2)
            status.String='请输入有限数值，且下限必须小于上限。';
            refresh(k); return;
        end
        % 手动输入可以超出当前滑块范围，并自动扩展滑块可调范围。
        sliderRange(k,:)=[min(sliderRange(k,1),limits(1)), ...
                          max(sliderRange(k,2),limits(2))];
        applyLimits(k,limits);
    end

    % 拖动时保持下限小于上限。
    function slideValue(src,k,j)
        if ~isgraphics(axesList(k)), return; end
        limits=get(axesList(k),'CLim'); value=src.Value;
        gap=max(diff(sliderRange(k,:))*1e-6,eps(max(abs(limits))));
        if j==1, value=min(value,limits(2)-gap);
        else, value=max(value,limits(1)+gap); end
        limits(j)=value;
        applyLimits(k,limits);
    end

    function applyLimits(k,limits)
        set(axesList(k),'CLim',limits);
        refresh(k); status.String='色阶已更新。';
        drawnow limitrate;
    end

    % 同步更新热图配色、文本框和滑块。
    function refresh(k)
        limits=get(axesList(k),'CLim');
        if k==2, colormap(axNeuron,activityMap(limits)); end
        currentText(k).String=sprintf('当前 color scale：[%.8g, %.8g]',limits);
        for j=1:2
            fields(k,j).String=sprintf('%.12g',limits(j));
            set(sliders(k,j),'Min',sliderRange(k,1),'Max',sliderRange(k,2), ...
                'Value',limits(j));
        end
    end

    % 还原两个面板的初始色阶。
    function resetValues(~,~)
        for k=1:2
            set(axesList(k),'CLim',initial(k,:)); refresh(k);
        end
        status.String='已恢复初始色阶。'; drawnow limitrate;
    end

    function skipExport(~,~)
        shouldExport=false;
        finish();
    end

    % 只关闭色阶面板，保留主图。
    function finish(varargin)
        if isgraphics(win), uiresume(win); delete(win); end
    end
end

function [keep, review, savedPath] = reviewNeurons(dff,ids,Fs,startSec,F0,autoExcluded,folder,originalDffPath,previousReview)
% 从同一 session 的 CNMF-E source-extraction MAT 读取空间分量与原始轨迹。
keep=[]; review=struct(); savedPath='';
% 直接打开检查版时可继续其记录；打开原始 dff 时可导入检查版恢复标记。
reviewInputPath='';
if isstruct(previousReview)&&isfield(previousReview,'CheckedNeuronIDs')
    choice=questdlg('当前 MAT 含检查记录，是否继续？','继续检查', ...
        '继续当前记录','导入其他记录','重新检查','继续当前记录');
    importPrevious=strcmp(choice,'导入其他记录');
    if strcmp(choice,'重新检查'), previousReview=struct();
    elseif isempty(choice), return; end
else
    previousReview=struct();
    choice=questdlg('是否导入上次保存的 neuron_dff_checked.mat？','导入检查记录', ...
        '导入上次结果','新建检查','取消运行','新建检查');
    importPrevious=strcmp(choice,'导入上次结果');
    if isempty(choice)||strcmp(choice,'取消运行'), return; end
end
if importPrevious
    [rf,rp]=uigetfile('*.mat','选择上次保存的检查结果 MAT',folder);
    if isequal(rf,0), return; end
    reviewInputPath=fullfile(rp,rf); prior=load(reviewInputPath,'review');
    assert(isfield(prior,'review')&&isstruct(prior.review)&& ...
        isfield(prior.review,'CheckedNeuronIDs')&&isfield(prior.review,'RejectedNeuronIDs'), ...
        '所选文件没有有效的神经元检查记录。');
    previousReview=prior.review;
end
[fn,fp]=uigetfile('*.mat','选择同一 session 的 CNMF-E neuron 文件（包含 A、C_raw）',folder);
if isequal(fn,0), return; end
sourcePath=fullfile(fp,fn); loaded=load(sourcePath);
if isfield(loaded,'neuron')
    neuron=loaded.neuron;
elseif isfield(loaded,'A')
    neuron=loaded;
else
    error('所选 MAT 必须包含 neuron 对象/结构体，或顶层变量 A、C_raw。');
end
A=reviewField(neuron,'A'); raw=reviewField(neuron,'C_raw');
assert(isnumeric(A)&&ismatrix(A)&&~isempty(A), ...
    '无法读取 neuron.A；若 neuron 加载为 uint32，请先将 CNMF-E 加入 MATLAB 路径再重新运行。');
assert(isnumeric(raw)&&isreal(raw)&&ismatrix(raw)&&~isempty(raw), ...
    '缺少 neuron.C_raw。需要真实 raw trace，不能用去噪后的 C 替代。');
assert(size(A,2)==size(raw,1)&&max(ids)<=size(A,2), ...
    '空间分量、raw trace 或原 neuron ID 不匹配，请选择同一 session 的 neuron 文件。');
assert(size(raw,2)==size(dff,2), ...
    'C_raw 有 %d 帧，但 dff 有 %d 帧；请先对齐两者帧范围，程序不会自动截断。', ...
    size(raw,2),size(dff,2));
% 检查导入记录是否对应同一源文件，避免把其他 session 的 ID 标记误用。
if isfield(previousReview,'SourceNeuronFile') && ~strcmpi(previousReview.SourceNeuronFile,sourcePath)
    answer=questdlg(sprintf(['上次 neuron 文件：%s\n本次 neuron 文件：%s\n' ...
        '请确认两者是同一 session 的同一份数据（如仅移动了文件）。'],previousReview.SourceNeuronFile,sourcePath), ...
        '核对记录来源','是同一份数据','取消','取消');
    if ~strcmp(answer,'是同一份数据'), return; end
end
if isfield(previousReview,'NumFrames')
    assert(previousReview.NumFrames==size(dff,2),'上次记录与本次 dff 帧数不匹配。');
end
if isfield(previousReview,'SourceNumNeurons')
    assert(previousReview.SourceNumNeurons==size(A,2),'上次记录与本次 neuron 总数不匹配。');
end
% 读取空间背景图，缺失时叠加各神经元的空间分量。
Cn=reviewField(neuron,'Cn');
if isempty(Cn) && isfield(loaded,'Cn'), Cn=loaded.Cn; end
if isnumeric(Cn)&&ismatrix(Cn)&&~isempty(Cn)&&numel(Cn)==size(A,1) ...
        && size(Cn,1)>1 && size(Cn,2)>1
    dims=size(Cn); background=double(Cn);
else
    options=reviewField(neuron,'options');
    d1=reviewField(options,'d1'); d2=reviewField(options,'d2');
    if isempty(d1)||isempty(d2)
        answer=inputdlg({'图像高度（像素）','图像宽度（像素）'}, ...
            '空间分量缺少图像尺寸，请输入原始成像尺寸',[1 45;1 45]);
        if isempty(answer), return; end
        d1=str2double(answer{1}); d2=str2double(answer{2});
    end
    validateattributes(d1,{'numeric'},{'scalar','integer','positive'});
    validateattributes(d2,{'numeric'},{'scalar','integer','positive'});
    dims=double([d1 d2]);
    assert(prod(dims)==size(A,1),'图像高×宽必须等于 A 的像素数。');
    background=reshape(full(sum(A,2)),dims);
end
% 按原始 ID 恢复上次标记和备注。
n=numel(ids); index=1; rejected=false(n,1); visited=false(n,1); notes=repmat({''},n,1);
if isfield(previousReview,'CheckedNeuronIDs')
    oldIDs=reshape(previousReview.CheckedNeuronIDs,1,[]);
    [found,oldIndex]=ismember(ids,oldIDs);
    rejected=ismember(ids,previousReview.RejectedNeuronIDs).';
    if isfield(previousReview,'Visited') && numel(previousReview.Visited)==numel(oldIDs)
        visited(found)=previousReview.Visited(oldIndex(found));
    end
    if isfield(previousReview,'Notes') && numel(previousReview.Notes)==numel(oldIDs)
        notes(found)=reshape(previousReview.Notes(oldIndex(found)),[],1);
    end
end
initialRejected=rejected;
t=startSec+(0:size(dff,2)-1)/Fs;
% 建立检查窗口和操作按钮。
win=figure('Name','逐个神经元检查','NumberTitle','off', ...
    'Units','pixels','Position',[100 100 1100 680], ...
    'Color','w','CloseRequestFcn',@cancelReview);
movegui(win,'center');
list=uicontrol(win,'Style','listbox','Units','normalized', ...
    'Position',[.015 .20 .14 .74],'Callback',@(src,~) showIndex(src.Value));
axPos=axes('Parent',win,'Position',[.20 .39 .27 .54]);
axRaw=axes('Parent',win,'Position',[.55 .62 .42 .29]);
axDff=axes('Parent',win,'Position',[.55 .23 .42 .29]);
linkaxes([axRaw axDff],'x');
flag=uicontrol(win,'Style','checkbox','Units','normalized', ...
    'Position',[.18 .15 .33 .045],'String','标记为有问题（保存时删除）', ...
    'BackgroundColor','w','Callback',@markNeuron);
uicontrol(win,'Style','text','Units','normalized','Position',[.18 .09 .08 .04], ...
    'String','备注：','BackgroundColor','w');
note=uicontrol(win,'Style','edit','Units','normalized', ...
    'Position',[.26 .09 .70 .045],'HorizontalAlignment','left','Callback',@saveNote);
info=uicontrol(win,'Style','text','Units','normalized','Position',[.18 .025 .45 .045], ...
    'HorizontalAlignment','left','BackgroundColor','w');
reviewButton('上一个',[.015 .10 .065 .05],@(~,~) moveBy(-1));
reviewButton('下一个',[.087 .10 .065 .05],@(~,~) moveBy(1));
reviewButton('跳过检查，直接画图',[.64 .025 .16 .045],@skipReview);
reviewButton('完成检查并另存 MAT',[.81 .025 .16 .045],@saveReview);
showNeuron();
uiwait(win);
if isgraphics(win), delete(win); end

    function reviewButton(label,position,callback)
        uicontrol(win,'Style','pushbutton','Units','normalized','Position',position, ...
            'String',label,'Callback',callback);
    end

    % 切换神经元前保存备注。
    function saveNote(varargin)
        notes{index}=note.String;
    end

    function moveBy(step)
        showIndex(max(1,min(n,index+step)));
    end

    % 所有切换途径都先保存当前备注。
    function showIndex(nextIndex)
        saveNote();
        index=nextIndex;
        showNeuron();
    end

    % 更新删除标记。
    function markNeuron(~,~)
        rejected(index)=logical(flag.Value); updateList();
    end

    % 刷新检查进度。
    function updateList()
        rows=cell(n,1);
        for j=1:n
            if rejected(j), state='删除';
            elseif visited(j), state='保留'; else, state='未查看'; end
            rows{j}=sprintf('ID %d  [%s]',ids(j),state);
        end
        set(list,'String',rows,'Value',index);
        info.String=sprintf('%d / %d；已查看 %d；标记删除 %d',index,n,nnz(visited),nnz(rejected));
    end

    % 同步显示空间位置、原始轨迹和 ΔF/F₀。
    function showNeuron()
        visited(index)=true; id=ids(index);
        set(flag,'Value',rejected(index)); note.String=notes{index};
        cla(axPos); imagesc(axPos,background); axis(axPos,'image');
        colormap(axPos,gray(256)); hold(axPos,'on');
        footprint=reshape(full(A(:,id)),dims);
        [peak,peakIndex]=max(footprint(:));
        if isfinite(peak)&&peak>0
            contour(axPos,footprint,[.2 .2]*peak,'r','LineWidth',1.4);
            [yy,xx]=ind2sub(dims,peakIndex);
            plot(axPos,xx,yy,'r+','MarkerSize',10);
            title(axPos,sprintf('Neuron ID %d 位置（红色 ROI）',id));
        else
            title(axPos,sprintf('Neuron ID %d：空间分量为空',id));
        end
        xlabel(axPos,'x (pixel)'); ylabel(axPos,'y (pixel)');
        cla(axRaw); plot(axRaw,t,full(raw(id,:)),'k');
        title(axRaw,sprintf('ID %d — raw trace (C\\_raw)',id)); ylabel(axRaw,'C\_raw');
        cla(axDff); plot(axDff,t,dff(index,:),'Color',[.8 .1 .1]);
        title(axDff,'\DeltaF/F_0'); ylabel(axDff,'\DeltaF/F_0'); xlabel(axDff,'Time (s)');
        xlim(axRaw,[t(1) t(end)]); updateList(); drawnow;
    end

    % 另存保留的神经元和完整检查历史。
    function saveReview(~,~)
        saveNote();
        selected=~rejected;
        if ~any(selected)
            info.String='至少保留一个 neuron。'; return;
        end
        [outName,outFolder]=uiputfile('*.mat','另存剔除后的 neuron_dff', ...
            fullfile(folder,'neuron_dff_checked.mat'));
        if isequal(outName,0), return; end
        candidatePath=fullfile(outFolder,outName);
        if strcmpi(candidatePath,sourcePath) || strcmpi(candidatePath,originalDffPath)
            info.String='请选择新的文件名，不能覆盖输入的 neuron / dff 文件。'; return;
        end
        result=struct();
        result.dff=dff(selected,:); result.Fs=Fs; result.neuronStartSec=startSec;
        result.F0=[]; if ~isempty(F0), result.F0=F0(selected,:); end
        keptIDs=ids(selected);
        result.originalNeuronIDs=keptIDs; result.ids=keptIDs;
        result.reviewVersion=1;
        result.C_raw=raw(keptIDs,:); result.A=A(:,keptIDs);
        result.Cn=background;
        % 原 ID 合并；已被上次检查版物理删除的 ID 继续保存在记录中。
        history={};
        recordIDs=ids; recordRejected=rejected; recordVisited=visited; recordNotes=notes;
        if isfield(previousReview,'CheckedNeuronIDs')
            absent=~ismember(oldIDs,ids);
            recordIDs=[ids oldIDs(absent)];
            recordRejected=[rejected;reshape(ismember(oldIDs(absent), ...
                previousReview.RejectedNeuronIDs),[],1)];
            oldVisited=false(numel(oldIDs),1); oldNotes=repmat({''},numel(oldIDs),1);
            if isfield(previousReview,'Visited'), oldVisited=previousReview.Visited(:); end
            if isfield(previousReview,'Notes'), oldNotes=previousReview.Notes(:); end
            recordVisited=[visited;oldVisited(absent)]; recordNotes=[notes;oldNotes(absent)];
            snapshot=previousReview;
            if isfield(snapshot,'History'), history=snapshot.History; snapshot=rmfield(snapshot,'History'); end
            history{end+1}=snapshot;
        end
        record=struct('Skipped',false,'SourceNeuronFile',sourcePath,'SourceDffFile',originalDffPath, ...
            'ImportedReviewFile',reviewInputPath,'CheckedAt',datestr(now,30), ...
            'NumFrames',size(dff,2),'SourceNumNeurons',size(A,2), ...
            'CheckedNeuronIDs',recordIDs,'RejectedNeuronIDs',recordIDs(recordRejected), ...
            'KeptNeuronIDs',keptIDs,'AutoExcludedNeuronIDs',autoExcluded, ...
            'AddedRejectedThisRun',ids(rejected & ~initialRejected), ...
            'RestoredThisRun',ids(~rejected & initialRejected), ...
            'Visited',recordVisited,'Notes',{recordNotes},'History',{history});
        result.deletedNeuronIDs=record.RejectedNeuronIDs;
        result.review=record;
        try
            save(candidatePath,'-struct','result','-v7.3');
        catch err
            info.String=['保存失败：' err.message]; return;
        end
        keep=selected; review=record; savedPath=candidatePath;
        uiresume(win); delete(win);
    end

    % 跳过本次修改并保留全部输入行。
    function skipReview(varargin)
        % 丢弃尚未保存的手动标记，不生成筛选 MAT，继续画图。
        keep=true(n,1); savedPath='';
        review=skippedReview(ids,autoExcluded);
        uiresume(win); delete(win);
    end

    % 取消本次运行。
    function cancelReview(varargin)
        keep=[]; uiresume(win); delete(win);
    end
end

function record=skippedReview(ids,autoExcluded)
record=struct('Skipped',true,'KeptNeuronIDs',ids,'RejectedNeuronIDs',[], ...
    'AutoExcludedNeuronIDs',autoExcluded);
end

% 兼容结构体字段和对象属性。
function value=reviewField(item,name)
value=[];
if (isstruct(item)&&isfield(item,name)) || (isobject(item)&&isprop(item,name))
    value=item.(name);
end
end
