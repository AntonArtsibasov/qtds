function lab1()
close all

% Матрица системы
A = [2 -1 1; 1 4 -3; 1 1 0];

% Выбор задания
As = task1(A);
U = task2(As);
task3();
task4(A, U);
end


% Для заданной системы x' = Ax третьего порядка выполнить следующие задания:

% а) найти общее решение системы
function As=task1(A)
disp('а) Найти общее решение системы.')

syms x(t) y(t) z(t)
X = [x(t); y(t); z(t)];

% Символьный аналог матрицы A
As = sym(A);

S = diff(X, t) - As*X;

sol = dsolve(S);

disp('Общее решение системы:')
disp('x(t)=')
fprintf('\b')
disp(sol.x)
fprintf('\b')
fprintf('\b')

disp('y(t)=')
fprintf('\b')
disp(sol.y)
fprintf('\b')
fprintf('\b')

disp('z(t)=')
fprintf('\b')
disp(sol.z)
disp('')
end




% б) определить тип точки покоя и исследовать ее на устойчивость
function U = task2(As)
disp('б) Определить тип точки покоя и исследовать ее на устойчивость.')
[U, L] = eig(As);

% Собственные значения и соответствующие им собственные векторы в массивах
% U и L не являются отсортированными. Поэтому производим необходимые
% действия, чтобы отсортировать собственные значения по возрастанию
% абсолютного значения.
sorted_m = sortrows([U; diag(L)']', 4)';
U = double(sorted_m(1:3, 1:3));
L = double(sorted_m(4, :));
disp('Набор собственных значений:')
disp(L)
fprintf('\b')
disp('Собственные векторы:')
disp(U)
fprintf('\b')
disp('Тип точки покоя:')
disp(' - узел')
disp('Устойчивость:')
disp(' - неустойчивый')
disp(' ')
end




% в) найти устойчивое, неустойчивое и центральное (если есть)
% подпространства
function task3()

disp('в) Найти устойчивое, неустойчивое и центральное (если есть) подпространства.')
% Все три собственных значения - положительны. Тогда неустойчивое
% подпространство совпадает с R^3. Устойчивое и центральное подпространства
% отсутствуют
disp("Неустойчивое подпространство совпадает с R^3." + ...
    " Устойчивое и центральное подпространства отсутствуют")
disp(' ')
end





% г) нарисовать фазовый портрет динамической системы, изобразив ход
% типичных фазовых траеторий, точку покоя, устойчивое, неустойчивое и
% центральное подпространства
function task4(A, U)
disp("г) Нарисовать фазовый портрет динамической системы, изобразив " + ...
    "ход типичных фазовых траеторий, точку покоя, устойчивое, " + ...
    "неустойчивое и центральное подпространства.")
N = 40;
Phi = (1:N)/N * 2*pi;
R = 40;
H = 40;
P1 = [R*cos(Phi); R*sin(Phi); repmat(H, 1, N)];
P2 = P1;
P2(3,:) = -P2(3,:);
P = [P1, P2];
P = U*P;
figure('Name', 'Фазовый портрет');
Tsp = [0, 4];
for j=1:size(P, 2)
    [~, Y] = ode45(@(t, x) -A*x, Tsp, P(:, j));
    trajectory = plot3(Y(:,1), Y(:,2), Y(:,3), 'Color', 'blue', 'LineWidth', 1.3);
    hold on; grid on
end

W1 = [R -R -R R; R R -R -R; 0 0 0 0];
W1_dop = U*W1;
pl = fill3(W1_dop(1,:), W1_dop(2,:), W1_dop(3,:), [.7 .7 .7], 'FaceAlpha', 0.5);

W2 = [[0; 0; H], [0; 0; -H]];
W2_dop = U*W2;
Oz = plot3(W2_dop(1,:), W2_dop(2,:), W2_dop(3,:), 'Color', 'red', 'LineWidth', 2);
pr = plot3(0, 0, 0, 'o', 'Color', 'b', 'MarkerSize', 10, 'MarkerFaceColor', '#D9FFFF');

legend([pl, trajectory, Oz, pr], {'Span$\{\vec{e}_1, \vec{e}_2\}$', 'Phase trajectories', 'Span$\{\vec{e}_3\}$', 'Equilibrium point'}, 'Interpreter', 'latex', 'Location', 'northeast')

xlabel('x');
ylabel('y');
zlabel('z');

view(325, 10)

set(gcf, 'color', 'white');
set(gcf, 'Units', 'normalized', 'outerposition', [0.25, 0.10, 0.45, 0.8]);
ax = gca;
ax.FontSize = 18;
end