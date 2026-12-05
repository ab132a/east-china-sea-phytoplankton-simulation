%% plot_five_group_response_curves.m
% 五类群浮游植物温度-光照-营养盐响应曲线
% 东海北部 0-D 箱式模型；参数源：12.2.docx 参数表“取值”列
% 方程（与 12.2.docx 中 OMML 公式一致）：
%   Growth_i = mu0_i * fT_i * LI_i * LNUT_i * Phy_i
%   fT_i     = exp(beta_i*T)                          % 非 CYANO 基线，无高温抑制
%   LI_i     = (I/I0_i)*exp(1-I/I0_i)                 % Steele 型，I=I0 时 LI=1
%   LNUT_i   = min(VN,VP)；DIA 取 min(VN,VP,VSi)      % Liebig 最小值
%   Vj_i     = NUT_j/(Kj_i*exp(beta_i*(T-TMEAN))+NUT_j)，TMEAN=12 degC
% 低温门控（敏感性，未确认）：g(T)=1/(1+exp(A-slope*T))
%   旧 CYANO: A=24, slope=2；PRO: A=38, slope=2；SYN: A=40, slope 未单列 -> 暂设 2 并标注
% 输出：fig0~fig4 PNG、5 个 CSV 数据表、命令窗口关键读数
% 绘图风格：白底、黑字、白底黑边图例

clear; clc; close all;

%% 1. 参数（五类群顺序：DIA, DINO, SYN, PRO, CRYPTO）
groups = {'DIA','DINO','SYN','PRO','CRYPTO'};
cn     = {'硅藻 DIA','甲藻 DINO','聚球蓝细菌 SYN','原绿球藻 PRO','隐藻 CRYPTO'};
mu0    = [1.00, 0.45, 0.60, 0.60, 0.70];          % 0 degC 最大生长率 day^-1
beta   = [0.050, 0.065, 0.064, 0.064, 0.060];     % 温度指数系数 degC^-1（表中称 Q10 系数）
I0     = [100, 120, 120, 60, 90];                 % 最优光强 W m^-2
KN     = [1.8, 1.0, 0.8, 0.8, 1.8];               % 氮半饱和 mmol(N) m^-3
KP     = [0.13, 0.09, 0.08, 0.08, 0.11];          % 磷半饱和 mmol(P) m^-3
KS_DIA = 1.0;                                     % 硅半饱和 mmol(Si) m^-3（仅 DIA）
r0     = [0.069, 0.069, 0.069, 0.069, 0.069];     % 0 degC 呼吸率 day^-1
kR     = [0.065, 0.064, 0.064, 0.065, 0.065];     % 呼吸温度系数 degC^-1
SR     = [0.40, 0.25, 0.25, 0.25, 0.25];          % 沉降速率 m day^-1
Hbox   = 10;                                      % 箱体深度 m
TMEAN  = 12;                                      % 半饱和参考温度 degC

colors = [0.043,0.310,0.541; 0.835,0.369,0.000; 0.000,0.620,0.451; ...
          0.482,0.196,0.580; 0.549,0.337,0.294];
styles = {'-','--','-','-.',':'};
markers = {'o','s','^','d','p'};

%% 2. 响应函数
muT   = @(g,T) mu0(g).*exp(beta(g).*T);
gate  = @(T,A,s) 1./(1+exp(A-s.*T));
LI    = @(g,I) (I./I0(g)).*exp(1-I./I0(g));
Keff  = @(K,g,T) K.*exp(beta(g).*(T-TMEAN));
Vnut  = @(NUT,K,g,T) NUT./(Keff(K,g,T)+NUT);
LNUT  = @(g,DIN,DIP,DSi,T) min([Vnut(DIN,KN(g),g,T); Vnut(DIP,KP(g),g,T); ...
        (g==1).*Vnut(DSi,KS_DIA,g,T) + (g~=1).*1], [], 1); % DIA 含硅项，其余硅项置 1 不参与限制

T    = linspace(0,32,641);
I    = linspace(0,400,801);
DINx = linspace(0,10,401);
DIPx = linspace(0,0.6,401);
DSIx = linspace(0,10,401);

set(groot,'defaultFigureColor','w','defaultAxesColor','w', ...
    'defaultTextColor','k','defaultAxesXColor','k','defaultAxesYColor','k', ...
    'defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei', ...
    'defaultLegendColor','w','defaultLegendEdgeColor','k');

%% 3. 图0 总览 2x3
figure('Position',[100,100,1500,850]);
subplot(2,3,1); hold on;
for g = 1:5
    plot(T, muT(g,T), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:80:numel(T), 'DisplayName',cn{g});
end
xregion(28,32,'FaceColor',[0.6,0.6,0.6],'FaceAlpha',0.15,'EdgeColor','none');
text(30,4.35,'28-32℃ 无高温抑制（外推区）','HorizontalAlignment','center','FontSize',8);
xlabel('温度 T (℃)'); ylabel('\mu(T)=\mu_0 e^{\beta T} (day^{-1})');
title('(a) 温度生长率（基线：纯指数）'); xlim([0,32]); ylim([0,4.8]); grid on; legend('Location','northwest','FontSize',8);

subplot(2,3,2); hold on;
plot(T, gate(T,24,2), 'Color',[0.4,0.4,0.4], 'LineWidth',2, 'DisplayName','旧 CYANO: A=24, 斜率=2');
plot(T, gate(T,38,2), 'Color',colors(4,:), 'LineStyle','-.', 'LineWidth',2, 'DisplayName','PRO: A=38, 斜率=2');
plot(T, gate(T,40,2), 'Color',colors(3,:), 'LineStyle','--', 'LineWidth',2, 'DisplayName','SYN: A=40, 斜率=2（假设，待确认）');
yline(0.5,'k:'); xlabel('温度 T (℃)'); ylabel('门控因子 g(T)=1/(1+e^{A-sT})');
title('(b) 低温门控因子（敏感性方案）'); xlim([0,32]); ylim([0,1.05]); grid on; legend('Location','southeast','FontSize',8);

subplot(2,3,3); hold on;
for g = 1:5
    plot(I, LI(g,I), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:100:numel(I), 'DisplayName',cn{g});
    plot(I0(g), 1, 'o', 'Color',colors(g,:), 'MarkerFaceColor','w', 'MarkerSize',8, 'LineWidth',1.6, 'HandleVisibility','off');
end
xlabel('光合有效辐射 I (W m^{-2})'); ylabel('L_I=(I/I_0)e^{1-I/I_0}');
title('(c) 光照响应（圆圈：各群最优光强 I0）'); xlim([0,400]); ylim([0,1.08]); grid on; legend('Location','northeast','FontSize',8);

subplot(2,3,4); hold on;
for g = 1:5
    plot(DINx, Vnut(DINx,KN(g),g,TMEAN), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:50:numel(DINx), 'DisplayName',cn{g});
    plot(KN(g), 0.5, 'o', 'Color',colors(g,:), 'MarkerFaceColor','w', 'MarkerSize',7, 'LineWidth',1.4, 'HandleVisibility','off');
end
yline(0.5,'k:'); xlabel('DIN (mmol(N) m^{-3})'); ylabel('V_N（T=12℃）');
title('(d) 氮限制响应（圆圈：V=0.5 的 KN）'); xlim([0,10]); ylim([0,1.02]); grid on; legend('Location','southeast','FontSize',8);

subplot(2,3,5); hold on;
for g = 1:5
    plot(DIPx, Vnut(DIPx,KP(g),g,TMEAN), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:50:numel(DIPx), 'DisplayName',cn{g});
    plot(KP(g), 0.5, 'o', 'Color',colors(g,:), 'MarkerFaceColor','w', 'MarkerSize',7, 'LineWidth',1.4, 'HandleVisibility','off');
end
yline(0.5,'k:'); xlabel('DIP (mmol(P) m^{-3})'); ylabel('V_P（T=12℃）');
title('(e) 磷限制响应（圆圈：V=0.5 的 KP）'); xlim([0,0.6]); ylim([0,1.02]); grid on; legend('Location','southeast','FontSize',8);

subplot(2,3,6); hold on;
plot(DSIx, Vnut(DSIx,KS_DIA,1,TMEAN), 'Color',colors(1,:), 'LineWidth',2, ...
    'Marker','o', 'MarkerIndices',1:50:numel(DSIx), 'DisplayName','硅藻 DIA（唯一受硅限制）');
plot(KS_DIA, 0.5, 'o', 'Color',colors(1,:), 'MarkerFaceColor','w', 'MarkerSize',8, 'LineWidth',1.6, 'HandleVisibility','off');
yline(0.5,'k:'); xlabel('DSi (mmol(Si) m^{-3})'); ylabel('V_{Si}（T=12℃）');
title('(f) 硅限制响应（仅 DIA）'); xlim([0,10]); ylim([0,1.02]); grid on; legend('Location','southeast','FontSize',8);
sgtitle('五类群浮游植物响应曲线总览（参数：12.2.docx 取值列；SYN 与 PRO 在温度/氮/磷上重合）');
exportgraphics(gcf,'fig0_overview_6panel.png','Resolution',300);

%% 4. 图1 温度详细
figure('Position',[100,100,1300,520]);
subplot(1,2,1); hold on;
for g = 1:5
    plot(T, muT(g,T), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:80:numel(T), 'DisplayName',cn{g});
end
plot(T, muT(4,T).*gate(T,38,2), '--', 'Color',colors(4,:), 'LineWidth',1.4, 'DisplayName','PRO + 门控(A=38,斜率=2)');
plot(T, muT(3,T).*gate(T,40,2), '--', 'Color',colors(3,:), 'LineWidth',1.4, 'DisplayName','SYN + 门控(A=40,斜率=2 假设)');
xregion(28,32,'FaceColor',[0.6,0.6,0.6],'FaceAlpha',0.15,'EdgeColor','none');
xlabel('温度 T (℃)'); ylabel('\mu(T) (day^{-1})');
title('(a) 生长率：基线与门控敏感性'); xlim([0,32]); ylim([0,4.8]); grid on; legend('Location','northwest','FontSize',8);
subplot(1,2,2); hold on;
for g = 1:5
    plot(T, exp(beta(g).*(T-TMEAN)), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'DisplayName',sprintf('%s \\beta=%.3f', cn{g}, beta(g)));
end
yline(1,'k:'); xline(TMEAN,'k:');
xlabel('温度 T (℃)'); ylabel('有效半饱和放大倍数 e^{\beta(T-12)}');
title('(b) 营养盐半饱和温度修正（T>12℃ 时 K 变大）'); xlim([0,32]); grid on; legend('Location','northwest','FontSize',8);
sgtitle('图1 温度响应详细图');
exportgraphics(gcf,'fig1_temperature_response.png','Resolution',300);

%% 5. 图2 光照详细
figure('Position',[100,100,1300,520]);
subplot(1,2,1); hold on;
for g = 1:5
    plot(I, LI(g,I), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:100:numel(I), 'DisplayName',cn{g});
    plot(I0(g), 1, 'o', 'Color',colors(g,:), 'MarkerFaceColor','w', 'MarkerSize',8, 'LineWidth',1.6, 'HandleVisibility','off');
end
xlabel('I (W m^{-2})'); ylabel('L_I'); title('(a) 纯光照响应因子（峰值在 I=I0）');
xlim([0,400]); ylim([0,1.08]); grid on; legend('Location','northeast','FontSize',8);
subplot(1,2,2); hold on;
for g = 1:5
    plot(I, muT(g,20).*LI(g,I), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:100:numel(I), ...
        'DisplayName',sprintf('%s \\mu(20℃)=%.2f', cn{g}, muT(g,20)));
end
xlabel('I (W m^{-2})'); ylabel('\mu(20℃)\cdot L_I (day^{-1})');
title('(b) 20℃ 光照调节后生长率（营养盐不限制）'); xlim([0,400]); grid on; legend('Location','northeast','FontSize',8);
sgtitle('图2 光照响应详细图');
exportgraphics(gcf,'fig2_light_response.png','Resolution',300);

%% 6. 图3 营养盐与温度修正
figure('Position',[100,100,1300,900]);
subplot(2,2,1); hold on;
for g = 1:5
    plot(DINx, Vnut(DINx,KN(g),g,TMEAN), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:50:numel(DINx), 'DisplayName',cn{g});
end
yline(0.5,'k:'); xlabel('DIN (mmol(N) m^{-3})'); ylabel('V_N（12℃）');
title('(a) 氮响应（参考温度 12℃）'); xlim([0,10]); ylim([0,1.02]); grid on; legend('Location','southeast','FontSize',8);
subplot(2,2,2); hold on;
for g = 1:5
    plot(DIPx, Vnut(DIPx,KP(g),g,TMEAN), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, ...
        'Marker',markers{g}, 'MarkerIndices',1:50:numel(DIPx), 'DisplayName',cn{g});
end
yline(0.5,'k:'); xlabel('DIP (mmol(P) m^{-3})'); ylabel('V_P（12℃）');
title('(b) 磷响应（参考温度 12℃）'); xlim([0,0.6]); ylim([0,1.02]); grid on; legend('Location','southeast','FontSize',8);
subplot(2,2,3); hold on;
for g = 1:5
    plot(T, Vnut(2.0,KN(g),g,T), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, 'DisplayName',cn{g});
end
xlabel('温度 T (℃)'); ylabel('V_N（DIN=2）'); title('(c) 固定 DIN=2 时升温使氮限制变强');
xlim([0,32]); ylim([0,1.02]); grid on; legend('Location','southwest','FontSize',8);
subplot(2,2,4); hold on;
for g = 1:5
    plot(T, Vnut(0.05,KP(g),g,T), 'Color',colors(g,:), 'LineStyle',styles{g}, 'LineWidth',2, 'DisplayName',cn{g});
end
xlabel('温度 T (℃)'); ylabel('V_P（DIP=0.05）'); title('(d) 固定 DIP=0.05 时升温使磷限制变强');
xlim([0,32]); ylim([0,1.02]); grid on; legend('Location','southwest','FontSize',8);
sgtitle('图3 营养盐响应与温度修正');
exportgraphics(gcf,'fig3_nutrient_response.png','Resolution',300);

%% 7. 图4 净比生长诊断（生长-呼吸-沉降，不含死亡与摄食）
muNet = @(g,T,Iv,DIN,DIP,DSi) muT(g,T).*LI(g,Iv).*LNUT(g,DIN,DIP,DSi,T) ...
        - r0(g).*exp(kR(g).*T) - SR(g)/Hbox;
figure('Position',[100,100,1300,520]);
scen = {100,2,0.10,5,'(a) I=100, DIN=2, DIP=0.10, DSi=5'; ...
        100,2,0.03,5,'(b) 低磷：I=100, DIN=2, DIP=0.03, DSi=5'};
for s = 1:2
    subplot(1,2,s); hold on;
    for g = 1:5
        plot(T, muNet(g,T,scen{s,1},scen{s,2},scen{s,3},scen{s,4}), 'Color',colors(g,:), ...
            'LineStyle',styles{g}, 'LineWidth',2, 'Marker',markers{g}, ...
            'MarkerIndices',1:80:numel(T), 'DisplayName',cn{g});
    end
    yline(0,'k','LineWidth',1);
    xregion(28,32,'FaceColor',[0.6,0.6,0.6],'FaceAlpha',0.15,'EdgeColor','none');
    xlabel('温度 T (℃)'); title(scen{s,5}); xlim([0,32]); grid on; legend('Location','northwest','FontSize',8);
    if s == 1, ylabel('净比生长率 (day^{-1})：生长-呼吸-沉降'); end
end
sgtitle('图4 净比生长率诊断（不含死亡与摄食；死亡一次/二次形式待确认）');
exportgraphics(gcf,'fig4_net_growth_diagnostic.png','Resolution',300);

%% 8. 关键读数与 CSV 输出
Tlist = [0,5,10,15,20,25,28,30,32];
muMat = zeros(numel(Tlist),5);
for g = 1:5, muMat(:,g) = muT(g,Tlist(:)); end
muTab = array2table([Tlist(:), muMat], ...
    'VariableNames', [{'T_degC'}, strcat('mu_',groups,'_per_day')]);
writetable(muTab,'temperature_growth_rates.csv');
disp('各温度生长率 day^-1：'); disp(muTab);
fprintf('Q10 = exp(10*beta)：'); fprintf(' %s=%.3f', groups{1}, exp(10*beta(1)));
for g = 2:5, fprintf('，%s=%.3f', groups{g}, exp(10*beta(g))); end; fprintf('\n');

fprintf('\n温度交叉点（0-32℃ 内无交叉则季节演替不能由温度生长率单独产生）：\n');
crossRows = {};
for i = 1:5
    for j = i+1:5
        if beta(i) == beta(j)
            fprintf('  %s-%s: beta 相同，无交叉\n', groups{i}, groups{j});
            crossRows(end+1,:) = {sprintf('%s-%s',groups{i},groups{j}), NaN}; %#ok<SAGROW>
        else
            tc = log(mu0(j)/mu0(i))/(beta(i)-beta(j));
            fprintf('  %s-%s: Tcross = %.2f ℃\n', groups{i}, groups{j}, tc);
            crossRows(end+1,:) = {sprintf('%s-%s',groups{i},groups{j}), tc}; %#ok<SAGROW>
        end
    end
end
writetable(cell2table(crossRows,'VariableNames',{'pair','T_cross_degC'}),'crossover_temperatures.csv');

Ilist = [20,50,60,100,120,150,200,300,400];
liMat = zeros(numel(Ilist),5);
for g = 1:5, liMat(:,g) = LI(g,Ilist(:)); end
liTab = array2table([Ilist(:), liMat], ...
    'VariableNames', [{'I_W_m2'}, strcat('LI_',groups)]);
writetable(liTab,'light_response_key_values.csv');
disp('关键光强下 LI：'); disp(liTab);

fprintf('\nN/P 限制转换阈值（摩尔 DIN:DIP 低于此值则氮限制，否则磷限制）：\n');
for g = 1:5, fprintf('  %s: KN/KP = %.3f\n', groups{g}, KN(g)/KP(g)); end
fprintf('DIA 硅限制阈值：DSi/DIN < %.3f 时硅比氮更限制；DSi/DIP < %.3f 时硅比磷更限制\n', ...
    KS_DIA/KN(1), KS_DIA/KP(1));

kRows = {};
for g = 1:5
    kRows(end+1,:) = {groups{g}, KN(g), KP(g), Keff(KN(g),g,25), Keff(KP(g),g,25)}; %#ok<SAGROW>
end
writetable(cell2table(kRows,'VariableNames',{'group','KN','KP','KN_eff_T25','KP_eff_T25'}), ...
    'nutrient_half_saturation.csv');

fprintf('\n净比生长诊断（I=100, DIN=2, DSi=5）：\n');
for DIPsc = [0.10, 0.03]
    fprintf(' DIP=%.2f：\n', DIPsc);
    for g = 1:5
        y = muNet(g,T,100,2,DIPsc,5);
        [ymax, imax] = max(y);
        fprintf('  %s: net(10℃)=%.3f, net(20℃)=%.3f, net(25℃)=%.3f, 峰值 %.3f 于 %.1f℃\n', ...
            groups{g}, muNet(g,10,100,2,DIPsc,5), muNet(g,20,100,2,DIPsc,5), ...
            muNet(g,25,100,2,DIPsc,5), ymax, T(imax));
    end
end
fprintf('\n完成：fig0~fig4 PNG 与 CSV 已写入当前目录。\n');
