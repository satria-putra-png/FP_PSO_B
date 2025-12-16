%% =============== GENETIC ALGORITHM OPTIMAL UNTUK RODA GIGI ===============
clear; clc; close all;

disp('=== GENETIC ALGORITHM OPTIMAL UNTUK RODA GIGI SPUR ===');
disp('Optimasi dengan Genetic Algorithm');

%% 1. PARAMETER INPUT
Ft = 5000;              % Gaya tangensial [N]
sigma_allow = 200e6;    % Tegangan bending izin [Pa]
sigma_h_allow = 1200e6; % Tegangan kontak izin [Pa]
E = 210e9;              % Modulus elastisitas [Pa]
v = 0.3;                % Poisson's ratio
alpha = 20 * pi/180;    % Sudut tekanan [rad]

%% 2. PARAMETER GA OPTIMAL
pop_size = 50;          % Ukuran populasi
max_gen = 100;          % Generasi maksimum
pc = 0.85;              % Probability crossover
pm_start = 0.2;         % Probability mutation awal
pm_end = 0.05;          % Probability mutation akhir
elite_count = 3;        % Jumlah elitisme

% Batas variabel [m, z, b, x]
lb = [2, 15, 20, -0.5];
ub = [10, 50, 100, 0.5];

%% 3. INISIALISASI POPULASI
fprintf('Inisialisasi populasi...\n');

% Inisialisasi populasi awal
population = zeros(pop_size, 4);
for i = 1:pop_size
    population(i,1) = lb(1) + rand()*(ub(1)-lb(1));
    population(i,2) = randi([lb(2), ub(2)]);
    population(i,3) = lb(3) + rand()*(ub(3)-lb(3));
    population(i,4) = lb(4) + rand()*(ub(4)-lb(4));
end

% Hitung fitness awal
fitness = zeros(pop_size, 1);
for i = 1:pop_size
    m = population(i,1); z = population(i,2); b = population(i,3); x = population(i,4);
    
    % Hitung volume
    volume = (pi/4) * (m*z)^2 * b * (1 - (1 - 2.5/z)^2);
    
    % Hitung constraints
    Y = 0.154 - (0.912/z) + 0.003*x;
    g1 = (Ft * Y) / (sigma_allow * b * m) - 1;
    
    K = sqrt((2*E)/(1 - v^2));
    g2 = (Ft/(b * m * z)) * K - sigma_h_allow;
    
    z_min = 17;
    g3 = z_min - (z * (cos(alpha))^3) / (2 - (cos(alpha))^2);
    
    numerator = sqrt((z + 2)^2 - (z*cos(alpha))^2) - z*sin(alpha);
    denominator = pi * m * cos(alpha);
    g4 = 1.2 - (numerator/denominator);
    
    % Hitung penalty
    penalty = 0;
    penalty_weight = 1e8;
    
    if g1 > 0, penalty = penalty + penalty_weight * (g1)^2; end
    if g2 > 0, penalty = penalty + penalty_weight * (g2)^2; end
    if g3 > 0, penalty = penalty + penalty_weight * (g3)^2; end
    if g4 > 0, penalty = penalty + penalty_weight * (g4)^2; end
    
    fitness(i) = volume + penalty;
end

% Simpan history
best_fitness_history = zeros(max_gen, 1);
best_individual_history = zeros(max_gen, 4);
avg_fitness_history = zeros(max_gen, 1);

%% 4. ITERASI GA - VERSI SEDERHANA TANPA ERROR
fprintf('\n=== PROSES GENETIC ALGORITHM OPTIMAL ===\n');
fprintf('Gen\t Best Fitness\t m(mm)\t z\t b(mm)\t x\t\t Volume(mm³)\n');
fprintf('------------------------------------------------------------------------\n');

for gen = 1:max_gen
    % Adaptive mutation probability
    pm = pm_start - (pm_start - pm_end) * (gen/max_gen);
    
    % 4.1. Seleksi (Tournament Selection)
    new_population = zeros(pop_size, 4);
    new_fitness = zeros(pop_size, 1);
    
    % Elitisme
    [sorted_fitness, sorted_idx] = sort(fitness);
    for i = 1:elite_count
        new_population(i,:) = population(sorted_idx(i),:);
        new_fitness(i) = sorted_fitness(i);
    end
    
    % Tournament selection untuk sisanya
    for i = (elite_count+1):pop_size
        % Pilih 3 individu random
        candidates = randi([1, pop_size], 1, 3);
        candidate_fitness = fitness(candidates);
        
        % Pilih yang fitness-nya terbaik (terkecil)
        [~, best_idx] = min(candidate_fitness);
        selected_idx = candidates(best_idx);
        
        new_population(i,:) = population(selected_idx,:);
        new_fitness(i) = fitness(selected_idx);
    end
    
    % 4.2. Crossover (Arithmetic Crossover) - PERBAIKAN: lebih sederhana
    for i = 1:2:pop_size-1
        if rand() < pc
            parent1 = new_population(i,:);
            parent2 = new_population(i+1,:);
            
            % Arithmetic crossover untuk kontinu
            alpha_cross = rand();
            child1 = zeros(1,4);
            child2 = zeros(1,4);
            
            % Untuk m, b, x (kontinu)
            child1([1,3,4]) = alpha_cross * parent1([1,3,4]) + (1-alpha_cross) * parent2([1,3,4]);
            child2([1,3,4]) = (1-alpha_cross) * parent1([1,3,4]) + alpha_cross * parent2([1,3,4]);
            
            % Untuk z (integer) - uniform crossover
            if rand() < 0.5
                child1(2) = parent1(2);
                child2(2) = parent2(2);
            else
                child1(2) = parent2(2);
                child2(2) = parent1(2);
            end
            
            % Boundary check untuk child
            for child_idx = 1:4
                if child1(child_idx) < lb(child_idx)
                    child1(child_idx) = lb(child_idx);
                end
                if child1(child_idx) > ub(child_idx)
                    child1(child_idx) = ub(child_idx);
                end
                if child2(child_idx) < lb(child_idx)
                    child2(child_idx) = lb(child_idx);
                end
                if child2(child_idx) > ub(child_idx)
                    child2(child_idx) = ub(child_idx);
                end
            end
            
            % Untuk z, bulatkan ke integer
            child1(2) = round(child1(2));
            child2(2) = round(child2(2));
            
            new_population(i,:) = child1;
            new_population(i+1,:) = child2;
        end
    end
    
    % 4.3. Mutation - PERBAIKAN: lebih sederhana
    for i = 1:pop_size
        if rand() < pm
            % Mutasi untuk setiap gen
            for j = 1:4
                if rand() < 0.3  % Probabilitas mutasi per gen
                    if j == 2  % z (integer)
                        % Mutasi integer
                        mutation_step = randi([-2, 2]);
                        new_population(i,j) = new_population(i,j) + mutation_step;
                    else  % m, b, x (kontinu)
                        % Mutasi Gaussian
                        mutation = (ub(j)-lb(j)) * 0.1 * randn();
                        new_population(i,j) = new_population(i,j) + mutation;
                    end
                    
                    % Boundary check
                    if new_population(i,j) < lb(j)
                        new_population(i,j) = lb(j);
                    end
                    if new_population(i,j) > ub(j)
                        new_population(i,j) = ub(j);
                    end
                    
                    % Untuk z, bulatkan ke integer
                    if j == 2
                        new_population(i,j) = round(new_population(i,j));
                    end
                end
            end
        end
    end
    
    % 4.4. Hitung fitness baru
    for i = 1:pop_size
        m = new_population(i,1); z = new_population(i,2); b = new_population(i,3); x = new_population(i,4);
        
        volume = (pi/4) * (m*z)^2 * b * (1 - (1 - 2.5/z)^2);
        
        Y = 0.154 - (0.912/z) + 0.003*x;
        g1 = (Ft * Y) / (sigma_allow * b * m) - 1;
        
        K = sqrt((2*E)/(1 - v^2));
        g2 = (Ft/(b * m * z)) * K - sigma_h_allow;
        
        z_min = 17;
        g3 = z_min - (z * (cos(alpha))^3) / (2 - (cos(alpha))^2);
        
        numerator = sqrt((z + 2)^2 - (z*cos(alpha))^2) - z*sin(alpha);
        denominator = pi * m * cos(alpha);
        g4 = 1.2 - (numerator/denominator);
        
        penalty = 0;
        penalty_weight = 1e8;
        
        if g1 > 0, penalty = penalty + penalty_weight * (g1)^2; end
        if g2 > 0, penalty = penalty + penalty_weight * (g2)^2; end
        if g3 > 0, penalty = penalty + penalty_weight * (g3)^2; end
        if g4 > 0, penalty = penalty + penalty_weight * (g4)^2; end
        
        new_fitness(i) = volume + penalty;
    end
    
    % Update populasi
    population = new_population;
    fitness = new_fitness;
    
    % 4.5. Simpan statistik
    [best_fitness, best_idx] = min(fitness);
    best_individual = population(best_idx,:);
    
    best_fitness_history(gen) = best_fitness;
    best_individual_history(gen,:) = best_individual;
    avg_fitness_history(gen) = mean(fitness);
    
    % 4.6. Tampilkan progress
    if mod(gen, 10) == 0 || gen == 1 || gen == max_gen
        current_volume = (pi/4) * (best_individual(1)*best_individual(2))^2 * best_individual(3) * (1 - (1 - 2.5/best_individual(2))^2);
        fprintf('%d\t %.2e\t %.2f\t %d\t %.1f\t %.3f\t %.0f\n', gen, ...
                best_fitness, best_individual(1), best_individual(2), ...
                best_individual(3), best_individual(4), current_volume);
    end
end

%% 5. HASIL OPTIMASI GA
fprintf('\n\n=== HASIL OPTIMASI GENETIC ALGORITHM ===\n');

% Individu terbaik
[best_fitness_final, best_idx_final] = min(fitness);
best_individual_final = population(best_idx_final,:);

m_opt = best_individual_final(1);
z_opt = best_individual_final(2);
b_opt = best_individual_final(3);
x_opt = best_individual_final(4);

% Hitung parameter optimal
volume_opt = (pi/4) * (m_opt*z_opt)^2 * b_opt * (1 - (1 - 2.5/z_opt)^2);

Y_opt = 0.154 - (0.912/z_opt) + 0.003*x_opt;
g1_opt = (Ft * Y_opt) / (sigma_allow * b_opt * m_opt) - 1;

K_opt = sqrt((2*E)/(1 - v^2));
g2_opt = (Ft/(b_opt * m_opt * z_opt)) * K_opt - sigma_h_allow;

z_min = 17;
g3_opt = z_min - (z_opt * (cos(alpha))^3) / (2 - (cos(alpha))^2);

numerator_opt = sqrt((z_opt + 2)^2 - (z_opt*cos(alpha))^2) - z_opt*sin(alpha);
denominator_opt = pi * m_opt * cos(alpha);
CR_opt = numerator_opt / denominator_opt;
g4_opt = 1.2 - CR_opt;

% Tampilkan hasil
fprintf('\nDIMENSI OPTIMAL GA:\n');
fprintf('----------------------------------------\n');
fprintf('Modul (m)        : %.2f mm\n', m_opt);
fprintf('Jumlah gigi (z)  : %d\n', z_opt);
fprintf('Lebar (b)        : %.1f mm\n', b_opt);
fprintf('Faktor koreksi (x): %.3f\n', x_opt);
fprintf('Diameter pitch   : %.1f mm\n', m_opt*z_opt);
fprintf('Volume material  : %.0f mm³\n', volume_opt);
fprintf('Contact Ratio    : %.3f\n', CR_opt);

% Tampilkan status constraints
fprintf('\nVALIDASI BATASAN TEKNIS:\n');
fprintf('----------------------------------------\n');

constraint_status = true;
constraints = [g1_opt, g2_opt, g3_opt, g4_opt];
constraint_names = {'Bending', 'Contact', 'Interference', 'Contact Ratio'};

for k = 1:4
    if constraints(k) <= 0
        fprintf('✓ %-15s: AMAN (g%d = %.4f)\n', constraint_names{k}, k, constraints(k));
    else
        fprintf('✗ %-15s: TIDAK AMAN (g%d = %.4f)\n', constraint_names{k}, k, constraints(k));
        constraint_status = false;
    end
end

fprintf('\n===========================================\n');
if constraint_status
    fprintf('✅ SEMUA BATASAN TERPENUHI!\n');
    fprintf('✅ DESAIN RODA GIGI OPTIMAL DAN AMAN!\n');
else
    fprintf('⚠ PERINGATAN: Beberapa batasan tidak terpenuhi!\n');
end
fprintf('===========================================\n');

%% 6. VISUALISASI GA
figure('Position', [100 100 1000 600]);

% Plot 1: Konvergensi fitness
subplot(2,3,1);
plot(1:max_gen, best_fitness_history, 'b-', 'LineWidth', 2);
hold on;
plot(1:max_gen, avg_fitness_history, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Generasi');
ylabel('Fitness');
title('Konvergensi Fitness GA');
legend('Best Fitness', 'Average Fitness');

% Plot 2: Evolusi variabel
subplot(2,3,2);
plot(1:max_gen, best_individual_history(:,1), 'g-', 'LineWidth', 2);
hold on;
stairs(1:max_gen, best_individual_history(:,2), 'b-', 'LineWidth', 2);
plot(1:max_gen, best_individual_history(:,3), 'm-', 'LineWidth', 2);
grid on;
xlabel('Generasi');
ylabel('Nilai');
title('Evolusi Variabel GA');
legend('m (mm)', 'z', 'b (mm)');

% Plot 3: Status constraints
subplot(2,3,3);
bar(1:4, constraints, 'FaceColor', 'flat');
hold on;
plot([0, 5], [0, 0], 'k--', 'LineWidth', 1.5);
grid on;
set(gca, 'XTick', 1:4, 'XTickLabel', {'Bending', 'Contact', 'Interf.', 'C.Ratio'});
ylabel('Nilai Constraint');
title('Status Constraints GA');

% Warna bar berdasarkan status
for i = 1:4
    if constraints(i) <= 0
        bar(i, constraints(i), 'g');
    else
        bar(i, constraints(i), 'r');
    end
end

% Plot 4: Visualisasi roda gigi
subplot(2,3,4);
theta = linspace(0, 2*pi, 100);
pitch_radius = m_opt * z_opt / 2;
x_circle = pitch_radius * cos(theta);
y_circle = pitch_radius * sin(theta);

plot(x_circle, y_circle, 'b-', 'LineWidth', 2);
hold on;

% Gambar beberapa gigi
num_teeth = min(8, z_opt);
for tooth = 1:num_teeth
    angle = (tooth-1) * (2*pi/z_opt);
    x1 = pitch_radius * cos(angle - pi/z_opt);
    y1 = pitch_radius * sin(angle - pi/z_opt);
    x2 = pitch_radius * cos(angle + pi/z_opt);
    y2 = pitch_radius * sin(angle + pi/z_opt);
    plot([x1, x2], [y1, y2], 'r-', 'LineWidth', 2);
end

axis equal;
grid on;
xlabel('x (mm)');
ylabel('y (mm)');
title(sprintf('Visualisasi Roda Gigi\nDp = %.1f mm, z = %d', m_opt*z_opt, z_opt));

% Plot 5: Ringkasan hasil
subplot(2,3,5);
text(0.1, 0.8, 'HASIL GA OPTIMAL:', 'FontSize', 11, 'FontWeight', 'bold');
text(0.1, 0.7, sprintf('m = %.2f mm', m_opt));
text(0.1, 0.6, sprintf('z = %d', z_opt));
text(0.1, 0.5, sprintf('b = %.1f mm', b_opt));
text(0.1, 0.4, sprintf('x = %.3f', x_opt));
text(0.1, 0.3, sprintf('Volume = %.0f mm³', volume_opt));
text(0.1, 0.2, sprintf('CR = %.3f', CR_opt));
axis off;

% Plot 6: Diversity populasi
subplot(2,3,6);
% Hitung diversity (standar deviasi fitness)
diversity = zeros(max_gen, 1);
for gen = 1:max_gen
    % Gunakan rata-rata fitness sebagai proxy diversity
    diversity(gen) = best_fitness_history(gen) / avg_fitness_history(gen);
end
plot(1:max_gen, diversity, 'c-', 'LineWidth', 2);
grid on;
xlabel('Generasi');
ylabel('Best/Avg Fitness Ratio');
title('Diversity Populasi GA');

sgtitle('HASIL OPTIMASI GENETIC ALGORITHM UNTUK RODA GIGI SPUR', 'FontSize', 14, 'FontWeight', 'bold');

%% 7. SIMPAN HASIL GA
fprintf('\n=== SIMPAN HASIL GA ===\n');
results_ga.m = m_opt;
results_ga.z = z_opt;
results_ga.b = b_opt;
results_ga.x = x_opt;
results_ga.volume = volume_opt;
results_ga.CR = CR_opt;
results_ga.constraints = constraints;
results_ga.fitness_history = best_fitness_history;
results_ga.avg_fitness_history = avg_fitness_history;

save('results_ga.mat', 'results_ga');
fprintf('Hasil GA disimpan ke: results_ga.mat\n');

%% 8. ANALISIS GA
fprintf('\n=== ANALISIS GA ===\n');
fprintf('Volume optimal       : %.0f mm³\n', volume_opt);
convergence_gen = find(best_fitness_history < 1.01*min(best_fitness_history), 1);
if ~isempty(convergence_gen)
    fprintf('Konvergensi tercapai : Generasi ke-%d\n', convergence_gen);
else
    fprintf('Konvergensi belum tercapai\n');
end
fprintf('Fitness akhir        : %.2e\n', best_fitness_final);
fprintf('Status feasibility   : %s\n', ternary(constraint_status, 'FEASIBLE', 'INFEASIBLE'));

function result = ternary(condition, true_val, false_val)
    if condition
        result = true_val;
    else
        result = false_val;
    end
end

disp(' ');
disp('=== GENETIC ALGORITHM OPTIMAL SELESAI ===');