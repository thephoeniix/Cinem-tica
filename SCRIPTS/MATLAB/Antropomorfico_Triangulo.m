% Validación de la cinemática inversa, directa y diferencial
% del robot SCARA de 3 gdl mediante la planificación de trayectorias
% utilizando polinomios de 5º orden para generar una trayectoria triangular en el plano x-y.
clc;
clear;
close all;

%% Parámetros de la trayectoria
tb = 2.5;    % Tiempo de cada segmento [s]
h     = 0.001;  % Paso de muestreo

% Definición de los puntos (x, y, z) en el espacio alcanzable para SCARA.


%   P1 = (0.25, 0.05, 0.30)
%   xd1 = 0.25;  yd1 = 0.05;  zd1 = 0.30;
%   P2 = (0.40, 0.10, 0.30)
%   xd2 = 0.40;  yd2 = 0.10;  zd2 = 0.30;
%   P3 = (0.30, 0.25, 0.30)
%   xd3 = 0.30;  yd3 = 0.25;  zd3 = 0.30;

% Para cerrar el triángulo se añade P1 nuevamente.
P1 = [0.25, 0.05, 0.30];
P2 = [0.40, 0.10, 0.30];
P3 = [0.30, 0.25, 0.30];
points = [P1; P2; P3; P1];

%% Parámetros del robot SCARA
% Longitudes de los eslabones (en metros)
L1 = 0.3;
L2 = 0.3;
% Para la articulación prismática se asume que la posición en z es directamente q3

%% Inicialización de variables para almacenar resultados
Xd = [];    Yd = [];    Zd = [];   % Trayectoria deseada
Xc = [];    Yc = [];    Zc = [];   % Trayectoria calculada (cinemática directa)
Xdp = [];   Ydp = [];   Zdp = []; % Velocidades deseadas
Xcp = [];   Ycp = [];   Zcp = []; % Velocidades calculadas (diferencial directa)
Q1 = [];    Q2 = [];    Q3 = [];    % Variables articulares
Temp = [];                  % Tiempo global

T = 0;  % Contador de tiempo global

%% Bucle para cada segmento (P1->P2, P2->P3, P3->P1)
for seg = 1:3
    % Puntos inicial y final para el segmento actual
    Pi = points(seg, :);
    Pf = points(seg+1, :);
    
    for t = 0:h:tb
        s = t / tb;
        % Polinomio de 5º orden para interpolación suave
        poly  = 10*s^3 - 15*s^4 + 6*s^5;
        dpoly = (30*s^2 - 60*s^3 + 30*s^4) / tb;  % Derivada con respecto a t
        
        % Trayectoria deseada (interpolación lineal entre puntos)
        xd = Pi(1) + (Pf(1) - Pi(1)) * poly;
        yd = Pi(2) + (Pf(2) - Pi(2)) * poly;
        zd = Pi(3) + (Pf(3) - Pi(3)) * poly;
        
        % Velocidades deseadas (derivadas de la interpolación)
        xdp = (Pf(1) - Pi(1)) * dpoly;
        ydp = (Pf(2) - Pi(2)) * dpoly;
        zdp = (Pf(3) - Pi(3)) * dpoly;
        
        %% Cinemática Inversa del robot SCARA
        % La parte planar se resuelve mediante un manipulador 2R:
        %   xd = L1*cos(q1) + L2*cos(q1+q2)
        %   yd = L1*sin(q1) + L2*sin(q1+q2)
        %
        % Se calcula q2:
        cos_q2 = (xd^2 + yd^2 - L1^2 - L2^2) / (2 * L1 * L2);
        % Limitar el valor para evitar errores numéricos
        cos_q2 = max(min(cos_q2, 1), -1);
        % Para la solución "codo abajo" se utiliza el negativo del seno:
        sin_q2 = -sqrt(1 - cos_q2^2);
        q2 = atan2(sin_q2, cos_q2);
        
        % Cálculo de q1:
        q1 = atan2(yd, xd) - atan2(L2*sin(q2), L1 + L2*cos(q2));
        
        % La articulación prismática q3 es directamente la coordenada z deseada.
        q3 = zd;
        
        %% Jacobiano del robot SCARA
        % Cinemática directa del SCARA:
        %   x = L1*cos(q1) + L2*cos(q1+q2)
        %   y = L1*sin(q1) + L2*sin(q1+q2)
        %   z = q3
        %
        % Jacobiano:
        J = [ -L1*sin(q1)-L2*sin(q1+q2), -L2*sin(q1+q2), 0;
               L1*cos(q1)+L2*cos(q1+q2),  L2*cos(q1+q2), 0;
               0,                        0,            1];
           
        %% Cinemática Diferencial Inversa
        % La parte planar (q1 y q2) se calcula usando la submatriz 2x2
        J_planar = J(1:2,1:2);
        qdp_planar = inv(J_planar) * [xdp; ydp];
        % La velocidad de la articulación prismática es directamente:
        q3_dot = zdp;
        % Vector de velocidades articulares:
        qdp = [qdp_planar; q3_dot];
        
        %% Cinemática Directa (validación)
        xc = L1*cos(q1) + L2*cos(q1+q2);
        yc = L1*sin(q1) + L2*sin(q1+q2);
        zc = q3;
        
        %% Cinemática Diferencial Directa
        DXC = J * qdp;
        xcp = DXC(1);
        ycp = DXC(2);
        zcp = DXC(3);
        
        %% Almacenamiento de resultados
        T = T + h;
        Temp = [Temp; T];
        
        Xd = [Xd; xd];
        Yd = [Yd; yd];
        Zd = [Zd; zd];
        
        Xdp = [Xdp; xdp];
        Ydp = [Ydp; ydp];
        Zdp = [Zdp; zdp];
        
        Xc = [Xc; xc];
        Yc = [Yc; yc];
        Zc = [Zc; zc];
        
        Xcp = [Xcp; xcp];
        Ycp = [Ycp; ycp];
        Zcp = [Zcp; zcp];
        
        Q1 = [Q1; q1];
        Q2 = [Q2; q2];
        Q3 = [Q3; q3];
    end
end

%% Gráficas

% Trayectoria en el espacio 3D
figure;
set(gcf, 'color', [1 1 1]);
plot3(Xd, Yd, Zd, 'r', Xc, Yc, Zc, '-.b', 'LineWidth', 1.5);
grid on;
title('Trayectorias en el espacio (SCARA)');
legend('Trayectoria deseada', 'Trayectoria calculada');
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');

% Posiciones cartesianas vs. tiempo
figure;
set(gcf, 'color', [1 1 1]);
subplot(3,1,1);
plot(Temp, Xd, 'r', Temp, Xc, '-.b', 'LineWidth', 1.5);
grid on;
title('Posiciones Cartesianas (SCARA)');
legend('x_d', 'x_c');
subplot(3,1,2);
plot(Temp, Yd, 'r', Temp, Yc, '-.b', 'LineWidth', 1.5);
grid on;
legend('y_d', 'y_c');
ylabel('Posición [m]');
subplot(3,1,3);
plot(Temp, Zd, 'r', Temp, Zc, '-.b', 'LineWidth', 1.5);
grid on;
legend('z_d', 'z_c');
xlabel('Tiempo [s]');

% Velocidades cartesianas vs. tiempo
figure;
set(gcf, 'color', [1 1 1]);
subplot(3,1,1);
plot(Temp, Xdp, 'r', Temp, Xcp, '-.b', 'LineWidth', 1.5);
grid on;
title('Velocidades Cartesianas (SCARA)');
legend('x_{dp}', 'x_{cp}');
subplot(3,1,2);
plot(Temp, Ydp, 'r', Temp, Ycp, '-.b', 'LineWidth', 1.5);
grid on;
legend('y_{dp}', 'y_{cp}');
ylabel('Velocidad [m/s]');
subplot(3,1,3);
plot(Temp, Zdp, 'r', Temp, Zcp, '-.b', 'LineWidth', 1.5);
grid on;
legend('z_{dp}', 'z_{cp}');
xlabel('Tiempo [s]');

% Posiciones articulares vs. tiempo (q1 y q2 en radianes, q3 en m)
figure;
set(gcf, 'color', [1 1 1]);
subplot(3,1,1);
plot(Temp, Q1*180/pi, 'r', 'LineWidth', 1.5);
grid on;
title('Posiciones Articulares (SCARA)');
legend('q_1 [°]');
subplot(3,1,2);
plot(Temp, Q2*180/pi, 'b', 'LineWidth', 1.5);
grid on;
legend('q_2 [°]');
ylabel('Ángulo [°]');
subplot(3,1,3);
plot(Temp, Q3, 'k', 'LineWidth', 1.5);
grid on;
legend('q_3 [m]');
xlabel('Tiempo [s]');