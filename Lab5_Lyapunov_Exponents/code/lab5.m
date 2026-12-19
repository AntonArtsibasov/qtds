function lab5()
close all

syms x y z

% Задаем функцию правой части системы
fun = [-x - 4*y;  x + z^2;  1 + x];

M = task1(fun, x, y, z);
[tsp, Y_arr] = task2(fun, x, y, z, M);
task3(fun, x, y, z, tsp, Y_arr);
end





% Для заданной системы 3-го порядка вычислить показатели Ляпунова, сделать рисунок.

% Нахождение траектории, ведущей к аттрактору
function M_end = task1(fun, x, y, z)
disp('-------------------------------------------------------------------')
disp('а) Нахождение траектории, ведущей к аттрактору.');

% Находим положения равновесия (ПР)
S = solve(fun, [x,y,z], 'real', true);
M = [double(S.x), double(S.y), double(S.z)];

% Вывод найденных ПР на экран
for i=1:size(M,1)
    disp(num2str(i)+"ое положение равновесия:")
    disp(M(i,:));
end

% Задаем матрицу Якоби
J(x, y, z) = jacobian(fun, [x, y, z]);

% Находим собственные значения матрицы линейного приближения в точках ПР
for i=1:size(M,1)
    J0 = double(J(M(i, 1), M(i, 2), M(i, 3)));
    D = eig(J0);
    disp('Собственные значения: ')
    fprintf('\b')
    disp(D.');
end


% Таким образом, найдено два положения равновесия. По действительным частям
% собственных значений матриц линейного приближения в данных точках, можно
% судить о том, что все два положения равновесия являются неустойчивыми.
% Поэтому в качестве начальной точки допустимо выбрать любую точку, не
% совпадающую с P1 и P2. Выберем в качестве начальной точки M0 точку,
% лежащую в некоторой окрестности точки P1, а именно:

% M0 = [P1_x + 0.1;  P1_y;  p1_z]

M0 = M(1,:) + [0.1, 0, 0];

disp('Начальная точка M0:')
disp(M0)

syms t

fd = matlabFunction(fun, 'Vars', {t, [x; y; z]});

T = 2000;

tsp = [0, T];

[~, Y_arr] = ode45(fd, tsp, M0);

disp('Значение решения задачи Коши с данной начальной точкой в момент времени t = ')
fprintf('\b\b')
disp(T)
fprintf('\b\b')
disp(':')
disp(Y_arr(end,:))

% Как можно видеть, значение решения в момент времени T, по своему порядку,
% сопостовимо с начальной точкой M0. Так на можем считать, что эта
% траектория привела нас достаточно близко к аттрактору. Построим эту
% траекторию:
figure('Name', 'Траектория, ведущая к аттрактору');
pl = plot3(Y_arr(:,1), Y_arr(:,2), Y_arr(:,3), 'Color', 'blue', 'LineWidth',0.1);

for i=1:length(pl)
    pl(i).Color = [pl(i).Color .2];
end

grid on
set(gcf, 'Units', 'normalized', 'outerposition', [0.30, 0.10, 0.4, 0.8]);
set(gcf, 'color', 'white');
%title('Траектория, ведущая к аттрактору');
xlabel('x')
ylabel('y')
zlabel('z')
ax = gca;
ax.FontSize = 24;

drawnow();

M_end = Y_arr(end,:);
end





% Нахождение самого аттрактора
function [tsp, Y_arr] = task2(fun, x, y, z, M_start)

syms t

fd = matlabFunction(fun, 'Vars', {t, [x; y; z]});

T = 2000;

tsp = 0:0.01:T;

[~, Y_arr] = ode45(fd, tsp, M_start);


figure('Name', 'Траектория на аттракторе');
pl = plot3(Y_arr(:,1), Y_arr(:,2), Y_arr(:,3), 'Color', 'red', 'LineWidth',0.1);

for i=1:length(pl)
    pl(i).Color = [pl(i).Color .2];
end

grid on
set(gcf, 'Units', 'normalized', 'outerposition', [0.32, 0.12, 0.4, 0.8]);
set(gcf, 'color', 'white');
%title('Траектория на аттракторе');
xlabel('x')
ylabel('y')
zlabel('z')
ax = gca;
ax.FontSize = 24;

drawnow();
    
end




% Нахождение старшего показателя Ляпунова
function task3(fun, x, y, z, tsp, Y_arr)

% Количество элементов во временном массиве
N = length(tsp);

% Величина s для нахождения показателей Ляпунова
s = round(N*0.01);

% Массив фундаментальных матриц
M_arr = zeros(3, 3, N);

% Задаем матрицу Якоби
J(x, y, z) = jacobian(fun, [x, y, z]);
J = matlabFunction(J);

% Начальное значение фундаментальной матрицы
M = eye(3);

M_arr(:, :, 1) = M;

for i=2:N

    J_i = double((J(Y_arr(i,1), Y_arr(i,2), Y_arr(i,3))+J(Y_arr(i-1,1), Y_arr(i-1,2), Y_arr(i-1,3)))/2);

    M = expm(J_i * (tsp(i) - tsp(i-1))) * M;

    M_arr(:, :, i) = M;
    if mod(i,s*10)==0
        disp("Блок с матричными умножениями готов на " + num2str(100*i/(N-1)) + "%")
    end
end

lam1_arr = ones(N, 1);
lam2_arr = lam1_arr;
lam3_arr = lam1_arr;

for i=2:N
    lam1_arr(i) = log(norm(M_arr(:,1,i)))/tsp(i);
    lam2_arr(i) = log(norm(M_arr(:,2,i)))/tsp(i);
    lam3_arr(i) = log(norm(M_arr(:,3,i)))/tsp(i);
end

eta1 = lam1_arr(N-s);
eta2 = lam2_arr(N-s);
eta3 = lam3_arr(N-s);

for i=N-s+1:N
    eta1 = max(eta1, lam1_arr(i));
    eta2 = max(eta2, lam2_arr(i));
    eta3 = max(eta3, lam3_arr(i));
end

figure('Name', 'Графики зависимостей от времени величин, сходящихся к показателям Ляпунова');
pl1 = plot(tsp, lam1_arr, 'Color', 'red', 'LineWidth',2);
hold on
pl2 = plot(tsp, lam2_arr, 'Color', 'green', 'LineWidth',2);
pl3 = plot(tsp, lam3_arr, 'Color', 'blue', 'LineWidth',2);
grid on
set(gcf, 'Units', 'normalized', 'outerposition', [0.34, 0.14, 0.4, 0.8]);
set(gcf, 'color', 'white');
%title('$\frac{\ln|\eta^{(k)}_i|}{t^*_i},\quad t^*_i=0, ... , 2000,\quad k=1, 2, 3$', 'Interpreter', 'latex');
legend([pl1 pl2 pl3], {'k=1', 'k=2', 'k=2'}, 'Location', 'northeast');
xlabel('$t^*_i=0, ... , 2000$', 'Interpreter', 'latex')
ylabel('$\frac{\ln|\eta^{(k)}_i|}{t^*_i},\quad k=1, 2, 3$', 'Interpreter', 'latex')
ax = gca;
ax.FontSize = 24;
drawnow();


disp('Приближенное значение показателя Ляпунова для первого решения:')
disp(eta1)

disp('Приближенное значение показателя Ляпунова для второго решения:')
disp(eta2)

disp('Приближенное значение показателя Ляпунова для третьего решения:')
disp(eta3)

disp('Старший показатель Ляпунова:')
disp(max([eta1, eta2, eta3]))
end
