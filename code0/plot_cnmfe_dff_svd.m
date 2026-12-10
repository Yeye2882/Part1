function [dff,F0,fig,excluded] = plot_cnmfe_dff_svd(neuron,Fs,varargin) % 计算分块 SVD 背景参考的 ΔF/F₀。
% 用法：[dff,F0,fig,excluded] = plot_cnmfe_dff_svd(neuron,Fs,'OutputPrefix','neuron_dff');
% NeuronID 是 neuron.C 的原始行号。排除行保留在 dff 中，整行填 NaN。

%% 1. 读取成像参数和活动矩阵
if nargin < 2 || isempty(Fs) % 未指定成像采样率时使用对象中的值。
    Fs = neuron.Fs; % 采样率单位为 Hz。
end
validateattributes(Fs,{'numeric'},{'scalar','real','finite','positive'}); % 核对时间轴尺度。
p = inputParser; % 解析可选参数。
addParameter(p,'OutputPrefix',''); % 默认仅返回结果并绘图。
parse(p,varargin{:}); % 读取保存选项。
prefix = char(p.Results.OutputPrefix); % 统一文件名前缀格式。
C = double(full(neuron.C)); % 读取去噪活动信号。
A = double(neuron.A); % 读取各神经元的空间权重。
[K,T] = size(C); % 获取神经元数量和帧数。
assert(K>0 && T>=2 && ismatrix(C) && isreal(C),'需要至少两帧的实数活动矩阵。'); % 核对活动数据。
assert(size(A,2)==K,'A 与 C 的神经元数不一致。'); % 核对空间分量数。
t = (0:T-1)/Fs; % 从零秒开始构建时间轴。

%% 2. 从分块 SVD 背景计算全时段固定基线
B = projectBlocks(neuron,A,T); % 累加分块背景投影。
energy = full(sum(A.^2,1))'; % 计算每个空间分量的平方和。
badA = ~isfinite(energy) | energy<=0; % 标记无效空间分量。
denominator = energy; % 保留原始能量供复核。
denominator(badA) = NaN; % 屏蔽无效分母。
B = B ./ denominator; % 把背景投影换算到活动信号尺度。
F0 = median(B,2); % 沿时间取每个神经元的背景中位数。
source = 'Block SVD background median'; % 保存基线来源。

%% 3. 逐行记录异常并计算比值
nBadB = sum(~isfinite(B),2); % 统计非有限背景帧。
nBadC = sum(~isfinite(C),2); % 统计非有限活动帧。
reason = strings(K,1); % 初始化排除原因。
reason(F0<0) = "F0 为负数"; % 标记负基线。
reason(F0==0) = "F0 为零"; % 标记零基线。
reason(~isfinite(F0)) = "F0 为 NaN 或 Inf"; % 标记非有限基线。
reason(nBadB>0) = "背景投影含 NaN 或 Inf"; % 优先报告背景异常。
reason(badA) = "空间分量 A 的平方和为零或非有限值"; % 标明投影失败的上游原因。
badActivity = nBadC>0;
both = badActivity & reason~=""; % 找出同时存在活动异常的行。
reason(both) = reason(both) + "，活动 C 也含 NaN 或 Inf"; % 追加活动异常原因。
reason(badActivity & ~both) = "活动 C 含 NaN 或 Inf"; % 记录单独的活动异常。
valid = reason==""; % 选择可用于除法的行。
dff = NaN(K,T); % 保留全部原始行号。
dff(valid,:) = C(valid,:) ./ F0(valid); % 用固定基线归一化去背景活动。
overflow = valid & any(~isfinite(dff),2); % 检查极小分母导致的数值溢出。
reason(overflow) = "归一化结果溢出"; % 记录比值异常。
dff(overflow,:) = NaN; % 屏蔽整行异常比值。
valid(overflow) = false;
ids = find(valid)'; % 获取有效神经元的原始行号。

%% 4. 输出人工复核表
NeuronID = find(~valid); % 仅列出被排除的神经元。
Baseline = F0(NeuronID); % 保存原始基线。
SpatialEnergy = energy(NeuronID); % 保存空间权重平方和。
BackgroundMin = min(B(NeuronID,:),[],2); % 记录背景最小值。
BackgroundMax = max(B(NeuronID,:),[],2); % 记录背景最大值。
ActivityMax = max(C(NeuronID,:),[],2); % 记录活动峰值。
BadBackgroundFrames = nBadB(NeuronID); % 列出异常投影帧数。
BadActivityFrames = nBadC(NeuronID); % 列出异常活动帧数。
Reason = reason(NeuronID); % 提取排除原因。
excluded = table(NeuronID,Baseline,SpatialEnergy,BackgroundMin,BackgroundMax, ... % 汇总基线与背景信息。
    ActivityMax,BadBackgroundFrames,BadActivityFrames,Reason); % 补充活动信息及原因。
fprintf('共 %d 个神经元，有效 %d 个，排除 %d 个（%.2f%%）。\n',K,numel(ids),height(excluded),100*height(excluded)/K); % 打印汇总。
disp(excluded); % 显示人工复核表。

%% 5. 先保存复核结果，再绘制有效神经元热图
if ~isempty(prefix) % 指定前缀时输出数据。
    save([prefix '.mat'],'dff','F0','Fs','t','ids','source','excluded','-v7.3'); % 保存完整结果和复核表。
    writetable(excluded,[prefix '_excluded.xlsx'],'WriteMode','replacefile'); % 覆盖旧表，避免残留上次记录。
end
if isempty(ids) % 允许全部神经元均被排除。
    fig = []; % 无有效行时返回空图窗句柄。
    warning('所有神经元均被排除，请查看 excluded 复核表。'); % 提示检查原因。
    return; % 跳过空热图。
end
fig = drawHeatmap(dff(ids,:),t,ids); % 按原始行号绘制有效活动。
if ~isempty(prefix) % 指定前缀时保存热图。
    print(fig,[prefix '.png'],'-dpng','-r300'); % 导出 300 dpi 图片。
end
end % 主函数结束。

function B = projectBlocks(neuron,A,T)           % 直接投影分块背景，避免重建整段背景电影。
assert(strcmpi(neuron.options.background_model,'svd'),'自动估计要求 SVD 背景模型。'); % 核对模型类型。
patches = neuron.P.mat_data.patch_pos;           % 从分块 MAT 文件读取坐标。
assert(iscell(patches) && isequal(size(patches),size(neuron.b)),'分块位置与 b 不匹配。'); % 核对分块排列。
height = neuron.options.d1;                      % 读取图像高度。
width = neuron.options.d2;                       % 读取图像宽度。
assert(size(A,1)==height*width,'A 的像素数与图像尺寸不符。'); % 核对空间网格。
coverage = zeros(height,width);                  % 累计各像素被使用的次数。
B = zeros(size(A,2),T);                          % 初始化所有神经元的投影。
for k = 1:numel(patches)                         % 依次处理每个空间分块。
    pos = double(patches{k}(:));                 % 坐标依次为起止行和起止列。
    validateattributes(pos,{'double'},{'numel',4,'integer','positive','finite'}); % 要求四个正整数坐标。
    assert(pos(1)<=pos(2) && pos(2)<=height && pos(3)<=pos(4) && pos(4)<=width,'分块坐标越界。'); % 检查边界与顺序。
    rows = (pos(1):pos(2)).';
    offsets = (pos(3)-1:pos(4)-1)*double(height);
    ix = rows + offsets; % 按 MATLAB 的列优先顺序取得本块像素在 A 中的行号。
    coverage(ix) = coverage(ix)+1;               % 记录当前分块的覆盖范围。
    Ak = A(ix(:),:);                             % 取出分块内的神经元空间权重。
    b = double(neuron.b{k});                     % 读取背景空间因子。
    f = double(neuron.f{k});                     % 读取背景时间因子。
    b0 = double(neuron.b0{k}(:));                % 将静态背景偏置整理为列向量。
    assert(size(b,1)==numel(ix) && size(b,2)==size(f,1) && size(f,2)==T && numel(b0)==numel(ix),'第 %d 块背景尺寸不匹配。',k); % 核对各因子的尺寸。
    B = B + ((Ak' * b) * f + Ak' * b0);          % 用矩阵乘法结合律计算每块的背景贡献。
end
assert(all(coverage==1,'all'),'分块必须无重叠且完整覆盖图像。'); % 防止漏算或重复计入像素。
end

function fig = drawHeatmap(Z,t,ids)       % 绘制所选神经元和时间段。
% 共用整张图的色阶；分别用正、负活动幅度的第 95 百分位设定饱和点。
% 零值保留为白色，不参与两侧分位数估计，避免静息帧淹没稀疏活动。
fraction = 0.95;
limits = [-amplitudeLimit(-Z(Z<0),fraction), amplitudeLimit(Z(Z>0),fraction)];
if ~any(limits), limits = [-1 1]; end           % 全零热图显示白色。
validateattributes(limits,{'numeric'},{'real','finite','numel',2,'increasing'}); % 检查颜色上下限。
fig = figure('Color','w','Position',[150 250 1100 260]); % 建立白底横向图窗。
ax = axes('Parent',fig);                         % 创建绘图区。
imagesc(ax,t,1:numel(ids),Z);                    % 每行对应一个神经元。
colormap(ax,activityMap(limits));                % 负值蓝、零白、正值红。
caxis(ax,limits);                                % 固定色轴范围。
set(ax,'YDir','reverse','FontName','Arial','FontSize',11,'TickDir','out', ...
    'TickLength',[.004 .004],'Box','off','LineWidth',.8); % 设置边框和刻度样式。
xlabel(ax,'Time (s)');                           % 横轴单位为秒。
ylabel(ax,'Neuron ID');                          % 纵轴标注原始行号。
step = ceil(numel(ids)/8);                % 控制纵轴标签密度。
ticks = unique([1 step:step:numel(ids)]);        % 始终标记第一行。
set(ax,'YTick',ticks,'YTickLabel',string(ids(ticks))); % 将显示位置映射回原始行号。
ylim(ax,[.5 numel(ids)+.5]);                     % 完整显示首尾两行。
cb = colorbar(ax);                               % 添加颜色条。
set(cb,'Units','normalized','Position',[.92 .22 .012 .73]); % 将颜色条放在右侧。
cb.Label.String = '\Delta F/F_0';                % 显示无量纲比值。
ax.Position = [.065 .22 .84 .73];                % 固定热图位置与大小。
end

function limit = amplitudeLimit(amplitudes,fraction)
limit = 0; % 该方向没有活动时，色阶从零开始或在零结束。
if ~isempty(amplitudes)
    amplitudes = sort(amplitudes(:));
    limit = amplitudes(ceil(fraction*numel(amplitudes)));
end
end

function map=activityMap(limits)
% 分别拉伸负值与正值的颜色范围，使不对称色阶下的零点也落在白色。
% 按 MATLAB 的颜色索引定位零值。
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
