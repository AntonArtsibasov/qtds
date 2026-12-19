function lab2()
close all

syms x y

% Задаем правую часть системы (в символьном виде)
f = [x*(1-x) - 2*x*y; 3*y*(1-y) - x*y];

S = task1(f, x, y);
task2(f, S, x, y);
end


% Для заданной системы 2-го порядка выполнить следующие задания:

% а) найти все положения равновесия
function S = task1(f, x, y)
disp('а) Найти все положения равновесия.')
S = solve(f, [x,y], 'real', true);

S = [S.x, S.y].';

disp('Найдено ')
fprintf('\b\b')
disp(size(S, 2))
fprintf('\b\b')
disp(' положения равновесия:')
disp('Координаты x: ')
fprintf('\b')
disp(S(1,:))
fprintf('\b\b')
disp('Координаты y: ')
fprintf('\b')
disp(S(2,:))
disp(' ');
end




% б) исследовать на устойчивость, для гиперболических точек указать тип
function task2(f, S, x, y)
disp('б) Исследовать на устойчивость, для гиперболических точек указать тип.')
J(x, y) = jacobian(f, [x, y]);
for j=1:size(S, 2)
    Sc = S(:, j);
    J0 = J(Sc(1), Sc(2));
    [V, D] = eig(J0);
    disp('Положение равновесия:')
    disp(Sc')
    fprintf('\b')
    disp('Собственные значения:')
    disp(double(diag(D)'))
    fprintf('\b')
    disp('Собственные векторы:')
    disp(double(V))

    task4(f, double(Sc), x, y, j)
    task3(double(Sc), double(V), double(D), f, x, y)
end
end



% в) для седловых точек найти (численно) устойчивое и неустойчивое многообразия
function task3(Sc, V, D, f, x, y)
if isreal(D) && (D(1,1)*D(2,2) < 0)
    syms t
    fd = matlabFunction(f, 'Vars', {t, [x; y]});

    tr = gobjects(1,2);

    for j=1:2
        Vc = V(:, j);
        Eps = 0.01;
        Vc = Vc/norm(Vc)*Eps;
        P = Sc + Vc;
        Tsp = [0, 6/D(j,j)];
        [~, Y1] = ode45(fd, Tsp, P);

        P = Sc - Vc;
        [~, Y2] = ode45(fd, Tsp, P);
        plot(Y1(:,1), Y1(:,2), 'Color', 0.5*[1+(-1)^j 0 1-(-1)^j], 'LineWidth', 2);
        hold on; grid on;
        tr(j)=plot(Y2(:,1), Y2(:,2), 'Color', 0.5*[1+(-1)^j 0 1-(-1)^j], 'LineWidth', 2);
    end
    pr = plot(Sc(1), Sc(2), 'o', 'Color', 'b', 'MarkerSize', 10, 'MarkerFaceColor', '#D9FFFF');
    xlim([Sc(1)-0.5, Sc(1)+0.5]);
    ylim([Sc(2)-0.5, Sc(2)+0.5]);
    legend([pr, tr(1), tr(2)], {"Седловая точка ("+num2str(Sc(1))+", "+num2str(Sc(2))+")", 'Устойчивое многообразие', 'Неустойчивое многообразие'}, 'Location', 'northeast')
else
    pr = plot(Sc(1), Sc(2), 'o', 'Color', 'b', 'MarkerSize', 10, 'MarkerFaceColor', '#D9FFFF');
    legend(pr, {"Положение равновесия ("+num2str(Sc(1))+", "+num2str(Sc(2))+")"}, 'Location', 'northeast')
end
end





% г) нарисовать фазовый портрет системы в окрестности положений равновесия
function task4(f, Sc, x, y, n)
figure('Name', "Фазовый портрет в окрестности положения равновесия ("+num2str(Sc(1))+", "+num2str(Sc(2))+")");
syms t
fd = matlabFunction(f, 'Vars', {t, [x; y]});
Area = [Sc(1)-0.5 Sc(1)+0.5; Sc(2)-0.5 Sc(2)+0.5];
N = 20;
X = (0:N)/N * (Area(1,2)-Area(1,1)) + Area(1,1);
Y = (0:N)/N * (Area(2,2)-Area(2,1)) + Area(2,1);
[X, Y] = meshgrid(X, Y);
U = zeros(length(X), length(Y));
v = U;
for i=1:size(X)
    for j=1:size(Y)
        P = [X(i,j); Y(i,j)];
        Z = double(fd(0, P));
        U(i, j) = Z(1);
        v(i, j) = Z(2);
    end
end

streamslice(X, Y, U, v, 10)
set(gcf, 'color', 'white');
set(gcf, 'Units', 'normalized', 'outerposition', [0.25+0.02*n, 0.05+0.02*n, 0.4, 0.8]);
xlabel('x');
ylabel('y');
ax = gca;
ax.FontSize = 22;
hold on
end