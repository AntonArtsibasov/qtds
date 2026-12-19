function lab6()
close all

syms x y z

% Задаем функцию правой части системы
fun = [-x - 4*y;  x + z^2;  1 + x];

Y_arr = task1(fun, x, y, z);
task2(Y_arr);
end





% Для заданной системы 3-го порядка и заданной локализирующей функции
% решить задачу локализации



% Нахождение траектории на аттракторе
function Y_arr = task1(fun, x, y, z)

% Используем точку на аттракторе в качестве начальной точки (эта точка была
% была найдена в ЛР6)
M_start = [-2.4384   -0.7160   -0.9843];

syms t

fd = matlabFunction(fun, 'Vars', {t, [x; y; z]});

T = 2000;

tsp = 0:0.01:T;

[~, Y_arr] = ode45(fd, tsp, M_start); 
end





% Нахождение границы множества Omega_{phi_1}
function task2(Y_arr)
Y = -1:0.1:2.5;
Z = -1.5:0.1:2;

% Массив значений параметра B
B = -50.005:0.01:50.005;

X1 = zeros(length(Y), length(Z));

% Функция зависимости параметра C от параметра B
C = @(x) (x - x^2 - 4)/x;

% Глобальный минимум каждой функции phi_B
phi_ex = @(x) x*C(x)/4 - (C(x)/x)^2;

for i=1:length(Y)
    for j=1:length(Z)
        M = -inf;
        for k=1:length(B)
            M_cur = phi_ex(B(k)) - B(k)*Y(i) - C(B(k)) * Z(j);
            M = max(M, M_cur);
        end
        X1(i,j) = M;
    end
end

[Y, Z] = meshgrid(Y, Z);

figure('Name', 'Нижняя граница оценки переменной x');
%H = surf(Y, Z, X1',  'EdgeColor',[0.2 0.2 0.2], 'EdgeAlpha',0.2, 'faceAlpha', 0.4);
H = surf(Y, Z, X1',  'EdgeColor',[0.1 0.1 1], 'EdgeAlpha',0.3, 'faceAlpha', 0.5);


% Разворот графика (чтобы направления осей совпадали с направлением осей
% при изображении траектории на аттракторе в ЛР5)
xx = get(H, 'XData');
yy = get(H, 'YData');
zz = get(H, 'ZData');
set(H, 'XData', zz, 'YData', xx, 'ZData', yy)
set(H, 'CData', get(H, 'XData'))

xlabel('x')
ylabel('y')
zlabel('z')
grid on
set(gcf, 'Units', 'normalized', 'outerposition', [0.28, 0.02, 0.4, 0.8]);
set(gcf, 'color', 'white');
%title('Нижняя граница оценки переменной x')
ax = gca;
ax.FontSize = 24;



figure('Name', 'Нижняя граница оценки переменной x, траектория на аттракторе и положения равновесия');
%h1 = surf(Y, Z, X1',  'EdgeColor',[0 0 0.8], 'EdgeAlpha',0.3, 'FaceColor', [0 0 0.8], 'FaceAlpha', 0.3);
h1 = surf(Y, Z, X1',  'EdgeColor',[0.1 0.1 1], 'EdgeAlpha',0.3, 'faceAlpha', 0.5);

xx = get(h1, 'XData');
yy = get(h1, 'YData');
zz = get(h1, 'ZData');
set(h1, 'XData', zz, 'YData', xx, 'ZData', yy)
set(h1, 'CData', get(H, 'XData'))

xlabel('x')
ylabel('y')
zlabel('z')
grid on
hold on
pl = plot3(Y_arr(:,1), Y_arr(:,2), Y_arr(:,3), 'Color', 'red', 'LineWidth',0.1);

pr1 = plot3(-1, 0.25, -1, 'o', 'Color', 'r', 'MarkerSize', 10, 'MarkerFaceColor', [1, 0.6, 1]);
pr2 = plot3(-1, 0.25, 1, 'o', 'Color', 'r', 'MarkerSize', 10, 'MarkerFaceColor',  [1, 0.6, 1]);


for i=1:length(pl)
    pl(i).Color = [pl(i).Color .2];
end
set(gcf, 'Units', 'normalized', 'outerposition', [0.32, 0.07, 0.4, 0.9]);
set(gcf, 'color', 'white');
leg = legend([h1, pl, pr1, pr2], {'Нижняя граница оценки переменной x', 'Траектория на аттракторе', 'Положение равновесия (-1, 0.25, -1)', 'Положение равновесия (-1, 0.25, 1)'}, 'FontSize', 8, 'Location','northoutside');
fontsize(leg, 14, 'points')
ax = gca;
ax.FontSize = 18;
end