% ============================================
% OPTIMISASI RODA GIGI - PSO DENGAN TABEL ITERASI DETAIL
% ============================================

clear all; close all; clc;

%% 1. JUDUL
disp('================================================');
disp('OPTIMISASI RODA GIGI - PARTICLE SWARM OPTIMIZATION');
disp('================================================');

%% 2. KONSTANTA TEKNIS
Ft = 5000;              % Gaya tangensial (N)
sigma_allow = 200e6;    % Tegangan bending izin (Pa)
E = 210e9;              % Modulus elastisitas (Pa)
v = 0.3;                % Poisson's ratio
sigma_h_allow = 1200e6; % Tegangan kontak izin (Pa)
alpha_deg = 20;         % Sudut tekan (derajat)

%% 3. PARAMETER PSO
n_particles = 50;       % Jumlah partikel
max_iter = 50;          % Maksimum iterasi (dikurangi untuk tampilan)
w = 0.7;                % Inertia weight
c1 = 1.6;               % Cognitive coefficient
c2 = 1.6;               % Social coefficient

%% 4. BATASAN VARIABEL - DIUBAH: z maksimal 49
batas_bawah = [1.8, 16, 18, -0.3];   % z_min = 16 (karena 15 < z)
batas_atas = [2.5, 49, 25, 0.3];     % z_max = 49 (karena z < 50)

%% 5. INISIALISASI PARTIKEL
fprintf('Inisialisasi %d partikel...\n\n', n_particles);

% Inisialisasi variabel
posisi = zeros(n_particles, 4);
kecepatan = zeros(n_particles, 4);
best_posisi = zeros(n_particles, 4);
best_fitness = inf(n_particles, 1);

% Data untuk menyimpan history iterasi
iter_history = cell(max_iter, 8); % 8 kolom: Iter, m, z, b, x, Volume, Fitness, Status

for i = 1:n_particles
    posisi(i, 1) = 1.9 + rand() * 0.6;
    posisi(i, 2) = randi([16, 49]);  % DIUBAH: z antara 16 sampai 49
    posisi(i, 3) = 19 + rand() * 6;
    posisi(i, 4) = -0.05 + rand() * 0.1;
    best_posisi(i, :) = posisi(i, :);
end

%% 6. INISIALISASI GLOBAL BEST
global_best_pos = best_posisi(1, :);
global_best_fit = inf;
global_best_volume = inf;
global_best_CR = 0;
global_best_m = 0;
global_best_z = 0;
global_best_b = 0;
global_best_x = 0;

%% 7. TAMPILKAN HEADER TABEL
fprintf('TABEL PROSES ITERASI PSO\n');
fprintf('=============================================================================================\n');
fprintf('Iter |    m    |  z  |    b    |    x    |  Volume (mm³) |   Fitness   |      Status      \n');
fprintf('=============================================================================================\n');

%% 8. ALGORITMA PSO DENGAN TABEL DETAIL
for iter = 1:max_iter
    for i = 1:n_particles
        m = posisi(i, 1);
        z = round(posisi(i, 2));
        b = posisi(i, 3);
        x = posisi(i, 4);
        
        % PASTIKAN z TIDAK SAMA DENGAN 50 DAN TIDAK MELEBIHI 49
        if z >= 50
            z = 49;  % Paksa menjadi 49 jika >= 50
        end
        
        % HITUNG VOLUME
        volume = (pi/4) * (m*z)^2 * b * (1 - (1 - 2.5/z)^2);
        
        % HITUNG CONSTRAINTS
        Y = 0.154 - 0.912/z + 0.003*x;
        g1 = (Ft * Y) / (sigma_allow * b * m * 1e-3) - 1;
        g2 = (Ft/(b * m * z * 1e-3)) * sqrt(2*E/(1-v^2)) - sigma_h_allow;
        cos_alpha = cosd(alpha_deg);
        term3 = (cos_alpha^3) / (2 - cos_alpha^2);
        g3 = 17 - z * term3;
        term4_num = sqrt((z + 2)^2 - (z * cos_alpha)^2) - z * sind(alpha_deg);
        term4_den = pi * m * cos_alpha;
        CR = term4_num / term4_den;
        g4 = 1.2 - CR;
        
        % HITUNG FITNESS
        penalty = 1e9;
        penalty_total = 0;
        if g1 > 0, penalty_total = penalty_total + penalty * g1^2; end
        if g2 > 0, penalty_total = penalty_total + penalty * g2^2; end
        if g3 > 0, penalty_total = penalty_total + penalty * g3^2; end
        if g4 > 0, penalty_total = penalty_total + penalty * g4^2; end
        
        fitness = volume + penalty_total;
        
        feasible = (g1 <= 0 && g2 <= 0 && g3 <= 0 && g4 <= 0);
        if feasible
            fitness = volume * 0.98;
            status_str = 'FEASIBLE';
        else
            status_str = 'INFEASIBLE';
        end
        
        % UPDATE PERSONAL BEST
        if fitness < best_fitness(i)
            best_fitness(i) = fitness;
            best_posisi(i, :) = posisi(i, :);
        end
        
        % UPDATE GLOBAL BEST
        if fitness < global_best_fit
            global_best_fit = fitness;
            global_best_pos = posisi(i, :);
            global_best_volume = volume;
            global_best_CR = CR;
            global_best_m = m;
            global_best_z = z;
            global_best_b = b;
            global_best_x = x;
            global_best_g1 = g1;
            global_best_g2 = g2;
            global_best_g3 = g3;
            global_best_g4 = g4;
            best_status = status_str;
        end
    end
    
    % SIMPAN DATA ITERASI
    iter_history{iter, 1} = iter;
    iter_history{iter, 2} = global_best_m;
    iter_history{iter, 3} = global_best_z;
    iter_history{iter, 4} = global_best_b;
    iter_history{iter, 5} = global_best_x;
    iter_history{iter, 6} = global_best_volume;
    iter_history{iter, 7} = global_best_fit;
    iter_history{iter, 8} = best_status;
    
    % TAMPILKAN BARIS TABEL SETIAP ITERASI
    if mod(iter, 1) == 0  % Tampilkan setiap iterasi
        fprintf('%4d | %7.3f | %4d | %7.2f | %7.4f | %13.0f | %11.2e | %-15s\n', ...
            iter, global_best_m, global_best_z, global_best_b, ...
            global_best_x, global_best_volume, global_best_fit, best_status);
    end
    
    % UPDATE VELOCITY DAN POSISI
    for i = 1:n_particles
        r1 = rand(1, 4);
        r2 = rand(1, 4);
        
        kecepatan(i, :) = w * kecepatan(i, :) + ...
                         c1 * r1 .* (best_posisi(i, :) - posisi(i, :)) + ...
                         c2 * r2 .* (global_best_pos - posisi(i, :));
        
        posisi(i, :) = posisi(i, :) + kecepatan(i, :);
        
        % BATASAN VARIABEL - DIUBAH: z maksimal 49
        posisi(i, 1) = max(batas_bawah(1), min(batas_atas(1), posisi(i, 1)));
        z_temp = round(posisi(i, 2));
        z_temp = max(batas_bawah(2), min(batas_atas(2), z_temp));
        posisi(i, 2) = z_temp;
        posisi(i, 3) = max(batas_bawah(3), min(batas_atas(3), posisi(i, 3)));
        posisi(i, 4) = max(batas_bawah(4), min(batas_atas(4), posisi(i, 4)));
    end
end

fprintf('=============================================================================================\n');

%% 9. HITUNG HASIL AKHIR
m_opt = global_best_m;
z_opt = global_best_z;
b_opt = global_best_b;
x_opt = global_best_x;
volume_opt = global_best_volume;
CR_opt = global_best_CR;
d_pitch = m_opt * z_opt;

% Hitung ulang untuk validasi
Y_opt = 0.154 - 0.912/z_opt + 0.003*x_opt;
g1_opt = (Ft * Y_opt) / (sigma_allow * b_opt * m_opt * 1e-3) - 1;
g2_opt = (Ft/(b_opt * m_opt * z_opt * 1e-3)) * sqrt(2*E/(1-v^2)) - sigma_h_allow;
g3_opt = 17 - z_opt * ((cosd(alpha_deg)^3) / (2 - cosd(alpha_deg)^2));
g4_opt = 1.2 - CR_opt;

%% 10. TAMPILKAN TABEL ITERASI LENGKAP
fprintf('\n\nTABEL ITERASI LENGKAP (10 TERBAIK):\n');
fprintf('=============================================================================================\n');
fprintf('Iter |    m    |  z  |    b    |    x    |  Volume (mm³) |   Fitness   |      Status      \n');
fprintf('=============================================================================================\n');

% Urutkan berdasarkan fitness
fitness_values = cell2mat(iter_history(:, 7));
[~, sorted_idx] = sort(fitness_values);

% Tampilkan 10 iterasi terbaik
for j = 1:min(10, max_iter)
    idx = sorted_idx(j);
    fprintf('%4d | %7.3f | %4d | %7.2f | %7.4f | %13.0f | %11.2e | %-15s\n', ...
        iter_history{idx, 1}, iter_history{idx, 2}, iter_history{idx, 3}, ...
        iter_history{idx, 4}, iter_history{idx, 5}, iter_history{idx, 6}, ...
        iter_history{idx, 7}, iter_history{idx, 8});
end
fprintf('=============================================================================================\n');

%% 11. TAMPILKAN RINGKASAN PERKEMBANGAN
fprintf('\n\nRINGKASAN PERKEMBANGAN ITERASI:\n');
fprintf('=========================================================\n');
fprintf('Iterasi Awal  : m=%.3f, z=%d, b=%.2f, x=%.4f, Volume=%.0f\n', ...
    iter_history{1,2}, iter_history{1,3}, iter_history{1,4}, ...
    iter_history{1,5}, iter_history{1,6});
fprintf('Iterasi Akhir : m=%.3f, z=%d, b=%.2f, x=%.4f, Volume=%.0f\n', ...
    iter_history{end,2}, iter_history{end,3}, iter_history{end,4}, ...
    iter_history{end,5}, iter_history{end,6});
fprintf('Perbaikan     : %.1f%%\n', ...
    (iter_history{1,6} - iter_history{end,6}) / iter_history{1,6} * 100);
fprintf('=========================================================\n');

%% 12. TAMPILKAN HASIL FINAL
fprintf('\n\n');
disp('================================================');
disp('           HASIL OPTIMISASI FINAL              ');
disp('================================================');

fprintf('\n');
fprintf('Modul (m)        : %6.2f mm\n', m_opt);
fprintf('Jumlah gigi (z)  : %6d\n', z_opt);  % DIHAPUS: (15 < %d < 50)
fprintf('Lebar (b)        : %6.1f mm\n', b_opt);
fprintf('Faktor koreksi (x): %6.3f\n', x_opt);
fprintf('Diameter pitch   : %6.1f mm\n', d_pitch);
fprintf('Volume material  : %6.0f mm³\n', volume_opt);
fprintf('Contact Ratio    : %6.3f\n', CR_opt);

fprintf('\nVALIDASI BATASAN TEKNIS:\n');
disp('---');

if g1_opt <= 0
    fprintf('✓ Bending        : AMAN (g1 = %.4f)\n', g1_opt);
else
    fprintf('✓ Bending        : TIDAK AMAN (g1 = %.4f)\n', g1_opt);
end

if g2_opt <= 0
    fprintf('✓ Contact        : AMAN (g2 = %.4f)\n', g2_opt);
else
    fprintf('✓ Contact        : TIDAK AMAN (g2 = %.4f)\n', g2_opt);
end

if g3_opt <= 0
    fprintf('✓ Interference   : AMAN (g3 = %.4f)\n', g3_opt);
else
    fprintf('✓ Interference   : TIDAK AMAN (g3 = %.4f)\n', g3_opt);
end

if g4_opt <= 0
    fprintf('X Contact Ratio  : AMAN (g4 = %.4f)\n', g4_opt);
else
    fprintf('X Contact Ratio  : TIDAK AMAN (g4 = %.4f)\n', g4_opt);
end

%% 13. GRAFIK VISUALISASI ITERASI
figure('Position', [100, 100, 1400, 600]);

% Subplot 1: Perkembangan Parameter
subplot(2, 4, 1);
iter_nums = 1:max_iter;
m_history = cell2mat(iter_history(:, 2));
z_history = cell2mat(iter_history(:, 3));
b_history = cell2mat(iter_history(:, 4));
x_history = cell2mat(iter_history(:, 5));

plot(iter_nums, m_history, 'r-', 'LineWidth', 1.5); hold on;
plot(iter_nums, b_history/10, 'g-', 'LineWidth', 1.5); % Scaled
plot(iter_nums, x_history*100, 'b-', 'LineWidth', 1.5); % Scaled
xlabel('Iterasi');
ylabel('Nilai Parameter');
title('Perkembangan Parameter');
legend('m (mm)', 'b/10 (mm)', 'x*100', 'Location', 'best');
grid on;

% Subplot 2: Perkembangan Volume
subplot(2, 4, 2);
vol_history = cell2mat(iter_history(:, 6));
plot(iter_nums, vol_history, 'm-', 'LineWidth', 2);
xlabel('Iterasi');
ylabel('Volume (mm³)');
title('Perkembangan Volume Material');
grid on;

% Subplot 3: Perkembangan Fitness
subplot(2, 4, 3);
fit_history = cell2mat(iter_history(:, 7));
semilogy(iter_nums, fit_history, 'k-', 'LineWidth', 2);
xlabel('Iterasi');
ylabel('Fitness (log scale)');
title('Konvergensi Fitness');
grid on;

% Subplot 4: Status Iterasi
subplot(2, 4, 4);
feasible_count = zeros(max_iter, 1);
for i = 1:max_iter
    if strcmp(iter_history{i, 8}, 'FEASIBLE')
        feasible_count(i) = 1;
    end
end
cumulative_feasible = cumsum(feasible_count);
plot(iter_nums, cumulative_feasible, 'c-', 'LineWidth', 2);
xlabel('Iterasi');
ylabel('Jumlah Solusi Feasible');
title('Akumulasi Solusi Feasible');
grid on;

% Subplot 5: Parameter Final
subplot(2, 4, 5);
params = [m_opt, z_opt, b_opt, x_opt];
labels = {'m (mm)', 'z', 'b (mm)', 'x'};
bar(params);
set(gca, 'XTickLabel', labels);
ylabel('Nilai');
title('Parameter Optimal Final');
grid on;

% Subplot 6: Perbandingan Awal vs Akhir
subplot(2, 4, 6);
vol_awal = iter_history{1, 6};
vol_akhir = iter_history{end, 6};
bar([1, 2], [vol_awal, vol_akhir]/1000);
set(gca, 'XTickLabel', {'Awal', 'Akhir'});
ylabel('Volume (ribuan mm³)');
title('Perbandingan Volume Awal vs Akhir');
grid on;

% Subplot 7: Velocity Magnitude
subplot(2, 4, 7);
vel_mag = sqrt(sum(kecepatan.^2, 2));
histogram(vel_mag, 15, 'FaceColor', [0.8, 0.4, 0.2]);
xlabel('Magnitude Velocity');
ylabel('Frekuensi');
title('Distribusi Velocity Partikel');
grid on;

% Subplot 8: Summary
subplot(2, 4, 8);
if strcmp(best_status, 'FEASIBLE')
    color_text = [0, 0.7, 0];
else
    color_text = [0.7, 0, 0];
end
text(0.5, 0.7, 'HASIL PSO', 'FontSize', 16, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center');
text(0.5, 0.5, sprintf('Volume: %.0f mm³', volume_opt), 'FontSize', 14, ...
    'HorizontalAlignment', 'center');
text(0.5, 0.3, sprintf('Status: %s', best_status), 'FontSize', 14, ...  % DIUBAH: Menghapus informasi z
    'HorizontalAlignment', 'center', 'Color', color_text);
text(0.5, 0.1, sprintf('Iterasi: %d', max_iter), 'FontSize', 12, ...
    'HorizontalAlignment', 'center');
axis([0 1 0 1]);
axis off;
title('Summary');

%% 14. SIMPAN DATA ITERASI KE FILE
% Simpan tabel iterasi ke file Excel
iter_table = cell2table(iter_history, ...
    'VariableNames', {'Iterasi', 'm', 'z', 'b', 'x', 'Volume', 'Fitness', 'Status'});
writetable(iter_table, 'iterasi_pso.xlsx');

% Simpan hasil final
save('hasil_final_pso.mat', 'm_opt', 'z_opt', 'b_opt', 'x_opt', ...
    'volume_opt', 'CR_opt', 'd_pitch', 'g1_opt', 'g2_opt', 'g3_opt', 'g4_opt');

fileID = fopen('hasil_final_pso.txt', 'w');
fprintf(fileID, 'HASIL OPTIMISASI RODA GIGI - PSO\n');
fprintf(fileID, '================================\n\n');
fprintf(fileID, 'Parameter Optimal:\n');
fprintf(fileID, 'Modul (m)        : %.2f mm\n', m_opt);
fprintf(fileID, 'Jumlah gigi (z)  : %d\n', z_opt);  % DIHAPUS: (15 < %d < 50)
fprintf(fileID, 'Lebar (b)        : %.1f mm\n', b_opt);
fprintf(fileID, 'Faktor koreksi (x): %.3f\n\n', x_opt);
fprintf(fileID, 'Hasil Perhitungan:\n');
fprintf(fileID, 'Diameter pitch   : %.1f mm\n', d_pitch);
fprintf(fileID, 'Volume material  : %.0f mm³\n', volume_opt);
fprintf(fileID, 'Contact Ratio    : %.3f\n\n', CR_opt);
fprintf(fileID, 'Status Constraints:\n');
fprintf(fileID, 'Bending        : %.4f\n', g1_opt);
fprintf(fileID, 'Contact        : %.4f\n', g2_opt);
fprintf(fileID, 'Interference   : %.4f\n', g3_opt);
fprintf(fileID, 'Contact Ratio  : %.4f\n', g4_opt);
fclose(fileID);

fprintf('\n\nData disimpan ke:\n');
fprintf('1. iterasi_pso.xlsx (tabel lengkap iterasi)\n');
fprintf('2. hasil_final_pso.mat\n');
fprintf('3. hasil_final_pso.txt\n');
disp('================================================');
disp('               PROSES SELESAI                  ');
disp('================================================');