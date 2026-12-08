% 选择一个数值型 TXT 文件，输入任意两列的列号（从 1 开始）。
% 按对应行计算平均误差 ME、均方误差 MSE、均方根误差 RMSE。
% 平均误差保留正负号，方向为所选第一列减去第二列。

[fileName, folder] = uigetfile('*.txt', '选择用于计算误差的 TXT 文件');
columnInput = inputdlg({'第一列的列号：', '第二列的列号：'}, ...
    '选择要比较的两列（列号从 1 开始）', [1 50], {'2', '3'});
columnNumbers = str2double(columnInput);

data = readmatrix(fullfile(folder, fileName), 'FileType', 'text');
x = data(:, columnNumbers(1));
y = data(:, columnNumbers(2));
difference = x - y;
meanError = mean(difference);
mseValue = mean(difference.^2);
rmseValue = sqrt(mseValue);

fprintf('文件：%s\n误差方向：第 %d 列减去第 %d 列\n', ...
    fileName, columnNumbers(1), columnNumbers(2));
fprintf('平均误差（ME） = %.10f\n', meanError);
fprintf('均方误差（MSE） = %.10f\n', mseValue);
fprintf('均方根误差（RMSE） = %.10f\n', rmseValue);
