function lab3()
close all

syms x y

fun = [cos(x+y) + sin(x) + sin(y) - 1; x - cos(x) + exp(y)];
J0 = task1(fun, x, y);
task2(fun, x, y, J0)
task3(fun, x, y)
end


% Для заданной системы 2-го порядка, имеющей нулевое положение равновесия:

% а) найти линейное приближение в нуле и записать характеристические числа;
function J0 = task1(fun, x, y)
disp('а) Найти линейное приближение в нуле и записать характеристические числа.')
J(x, y) = jacobian(fun, [x, y]);
J0 = J(0, 0);
D = eig(J0);
disp('Собственные значения: ')
fprintf('\b')
disp(D.');
end




% б) построить нормальную форму 2-го порядка
function task2(fun, x, y, J0)
disp('б) Построить нормальную форму 2-го порядка.')
B = [[x^2; 0], [x*y; 0], [y^2; 0], [0; x^2], [0; x*y], [0; y^2]]; % стандартный базис
CVF = @(A, B) jacobian(B, [x,y])*A - jacobian(A, [x,y])*B;
adA = @(X) CVF(J0*[x;y], X);
disp('Выбран стандартный базис - {[x^2; 0], [x*y; 0], [y^2; 0], [0; x^2], [0; x*y], [0; y^2]}')
disp('Образы базисных полей:');
for j=1:size(B,2)
    C0 = simplify(adA(B(:,j)));
    disp(C0);
end

% *Со стороны пользователя производится самостоятельное составление матрицы 
% линейного оператора на основе выведенных образов базисных векторов*

F = [1 1 0 -1 0 0;
     2 1 2 0 -1 0;
     0 1 1 0 0 -1;
     -1 0 0 1 1 0;
     0 -1 0 2 1 2
     0 0 -1 0 1 1];

E = eye(6);
S = [F, E];
Sr = rref(S);

disp('Результат приведения расширенной матрицы ЛО к ступенчатому виду')
disp(Sr);
disp('Как мы видим, линейно независимыми являются стобцы с номерами: 1 2 3 4 7 8')
disp(' ')

u = sym(S(:, [1 2 3 4 7 8]));
h2 = taylor(fun, [x y], 'Order', 3) - taylor(fun, [x y], 'Order', 2);
disp('Квадратичные слагаемые в разложении в ряд Тейлора исходной функции fun:')
disp(h2)
T1 = sym([-1/2 -1 -1/2 1/2 0 1/2])';
T2 = u\T1;
T2(1:4) = 0;
g2 = double(u*T2);
disp(' ');
disp('В выбранном базисе, координаты g2 имеют вид:')
disp(g2);
nf = J0*[x; y] + [x*y; 0];
disp(' ');
disp('Нормальная форма 2-го порядка:')
disp(nf);
end



% в) построить фазовый портрет системы в окрестности нулевого положения
% равновесия
function task3(fun, x, y)
f_n = [x+y+x*y; x+y];
figure('Name', 'в) Фазовый портрет исходной системы в окрестности нулевого положения равновесия');
syms t
fd = matlabFunction(fun, 'Vars', {t, [x; y]});
fn = matlabFunction(f_n, 'Vars', {t, [x; y]});
Area = 0.4*[-1 1; -1 1];
N = 20;
X = (0:N)/N * (Area(1,2)-Area(1,1)) + Area(1,1);
Y = (0:N)/N * (Area(2,2)-Area(2,1)) + Area(2,1);
[X, Y] = meshgrid(X, Y);
U1 = zeros(length(X), length(Y));
v1 = U1;
U2 = U1;
v2 = U1;
for i=1:size(X)
    for j=1:size(Y)
        P = [X(i,j); Y(i,j)];
        Z1 = double(fd(0, P));
        U1(i, j) = Z1(1);
        v1(i, j) = Z1(2);
        Z2 = double(fn(0, P));
        U2(i, j) = Z2(1);
        v2(i, j) = Z2(2);
    end
end

streamslice(X, Y, U1, v1, 10)
set(gcf, 'color', 'white');
hold on
pr = plot(0, 0, 'o', 'Color', 'b', 'MarkerSize', 10, 'MarkerFaceColor', '#D9FFFF');
set(gcf, 'Units', 'normalized', 'outerposition', [0.25, 0.05, 0.45, 0.85]);
legend(pr, 'Положение равновесия (0, 0)', 'Location', 'northeast')
ax = gca;
ax.FontSize = 24;
xlabel('x');
ylabel('y');

figure('Name', 'в) Фазовый портрет нормальной формы второго порядка в окрестности нулевого положения равновесия');
streamslice(X, Y, U2, v2, 10)
set(gcf, 'color', 'white');
hold on
pr = plot(0, 0, 'o', 'Color', 'b', 'MarkerSize', 10, 'MarkerFaceColor', '#D9FFFF');
set(gcf, 'Units', 'normalized', 'outerposition', [0.28, 0.08, 0.45, 0.85]);
legend(pr, 'Положение равновесия (0, 0)', 'Location', 'northeast')
ax = gca;
ax.FontSize = 24;
xlabel('x');
ylabel('y');
end