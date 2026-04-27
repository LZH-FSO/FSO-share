% 假设 phz 是你生成的相位屏 (单位：rad)
N = size(PhaseMatrix_vpi_TF1,1);
filename = 'PhaseMatrix_vpi_TF1.dat';

% 保存为无表头、空格分隔的.dat格式
fid = fopen(filename, 'w');
for i = 1:N
    fprintf(fid, '%g ', PhaseMatrix_vpi_TF1(i,:));  % 每行写一整行，用空格分隔
    fprintf(fid, '\n');             % 换行
end
fclose(fid);

pwd

