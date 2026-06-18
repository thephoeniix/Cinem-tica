%  ============================ Autores ============================
%  José Ángel Huerta Ríos - A01710607
%  Ricardo Sierra Roa - A01709887
%  =================================================================

% Validación de la cinemática inversa, directa y diferencial del robot
% SCARA de 3 gdl mediante la planeación de trayectorias variantes en el tiempo

% *******************
clc; close all; clear all;
% *******************

% PARÁMETROS de la trayectoria
r  = 0.1;  % radio [m] (para flor o círculo)
cx = 0.3;  % [m]
cy = 0.0;  % [m]
T  = 5;    % segundos
w  = 2*pi/T;   % frecuencia angular [rad/s]
w2 = 8*w;      % [rad/s]
A  = 0.15;     % [m]
bias = 0.3;    % [m]
t0 = 0;        % tiempo de inicio
tf = 20;       % tiempo final
h  = 0.001;    % Paso de muestreo
n  = 3;        % para la flor de n pétalos

% Parámetros D-H
a1 = 0.4;
a2 = 0.3;
d1 = 0.5;

% *******************
Xd=[]; Yd=[]; Zd=[];
Xc=[]; Yc=[]; Zc=[];

Xdp=[]; Ydp=[]; Zdp=[];
Xcp=[]; Ycp=[]; Zcp=[];

Q1=[]; Q2=[]; D3=[];

Temp=[];

% ===================== TRIÁNGULO INTERPOLADO (5º Orden) =====================
% Definimos 3 puntos en XY:
P = [0.2, 0.3;   % P1
     0.4, 0.4;   % P2
     0.6, 0.1];  % P3

% Tiempo de cada segmento (dividimos tf en 3 tramos)
Nseg = 3;
segTime = tf / Nseg;  % cada segmento dura tf/3

% Matriz de ecuaciones para polinomio de 5° orden en [0, segTime]
Tmat = [1  0       0^2       0^3       0^4        0^5;
        0  1     2*0       3*0^2     4*0^3      5*0^4;
        0  0       2       6*0       12*0^2     20*0^3;
        1  segTime segTime^2 segTime^3 segTime^4 segTime^5;
        0  1     2*segTime  3*segTime^2 4*segTime^3 5*segTime^4;
        0  0       2        6*segTime   12*segTime^2 20*segTime^3];

% Calculamos los coeficientes A_i, B_i para x(t) y y(t) en cada segmento
% A_i -> coeficientes del polinomio en x
% B_i -> coeficientes del polinomio en y
A = zeros(6,Nseg);  % cada columna tendrá A1, A2, ...
B = zeros(6,Nseg);

for i = 1:Nseg
    i_next = mod(i, Nseg) + 1;  % P1->P2->P3->P1
    x_i = P(i,1);   y_i = P(i,2);
    x_f = P(i_next,1);  y_f = P(i_next,2);

    % Condiciones de frontera (pos, vel, acel INICIAL y FINAL)
    Xcond = [x_i; 0; 0; x_f; 0; 0];
    Ycond = [y_i; 0; 0; y_f; 0; 0];

    A(:,i) = Tmat \ Xcond;
    B(:,i) = Tmat \ Ycond;
end

% ==================== BUCLE PRINCIPAL ====================
for t_= t0 : h : tf
    % Determinamos en qué segmento estamos
    %  Segmento 1:   [0, segTime)
    %  Segmento 2:   [segTime, 2*segTime)
    %  Segmento 3:   [2*segTime, 3*segTime=tf]
    if (t_ <= segTime)
        iSeg = 1;
        tau = t_;  % tiempo local del segmento
    elseif (t_ <= 2*segTime)
        iSeg = 2;
        tau = t_ - segTime;
    else
        iSeg = 3;
        tau = t_ - 2*segTime;
    end

    % Evaluar polinomio de 5° orden en [0, segTime] con tiempo local tau
    Ai = A(:,iSeg);   Bi = B(:,iSeg);

    xd = Ai(1) + Ai(2)*tau + Ai(3)*tau^2 + Ai(4)*tau^3 + Ai(5)*tau^4 + Ai(6)*tau^5;
    yd = Bi(1) + Bi(2)*tau + Bi(3)*tau^2 + Bi(4)*tau^3 + Bi(5)*tau^4 + Bi(6)*tau^5;
    zd = 0.4;   % Z constante (o lo que desees)

    % Velocidades (derivada analítica o con gradient). Analíticamente:
    xdp = Ai(2) + 2*Ai(3)*tau + 3*Ai(4)*tau^2 + 4*Ai(5)*tau^3 + 5*Ai(6)*tau^4;
    ydp = Bi(2) + 2*Bi(3)*tau + 3*Bi(4)*tau^2 + 4*Bi(5)*tau^3 + 5*Bi(6)*tau^4;
    zdp = 0;    % derivada en z

    %======================================================================
    % CINEMÁTICA INVERSA DE POSICIÓN
    pb = -1;  % +1 codo abajo, -1 codo arriba
    D  = (xd^2 + yd^2 - a1^2 - a2^2) / (2*a1*a2);

    % Evitar valores fuera de [-1,1]
    if abs(D) > 1
        D = sign(D);
    end

    q2 = atan2( pb * sqrt(1 - D^2), D );
    q1 = atan2(yd, xd) - atan2(a2*sin(q2), a1 + a2*cos(q2));
    d3 = d1 - zd;

    %======================================================================
    % JACOBIANO
    j11 = -a2*sin(q1)*cos(q2) - a2*cos(q1)*sin(q2) - a1*sin(q1);
    j12 = -a2*sin(q2)*cos(q1) - a2*cos(q2)*sin(q1);
    j13 =  0;

    j21 =  a2*cos(q1)*cos(q2) - a2*sin(q1)*sin(q2) - a1*cos(q1);
    j22 = -a2*sin(q1)*sin(q2) + a2*cos(q1)*cos(q2);
    j23 =  0;

    j31 =  0;
    j32 =  0;
    j33 = -1;

    J = [j11 j12 j13;
         j21 j22 j23;
         j31 j32 j33];

    %======================================================================
    % CINEMÁTICA DIFERENCIAL INVERSA
    % [q1p; q2p; d3p] = inv(J)*[xdp; ydp; zdp]
    qdp = J \ [xdp; ydp; zdp];

    %======================================================================
    % CINEMÁTICA DIRECTA DE POSICIÓN
    xc = a2*cos(q1)*cos(q2) - a2*sin(q1)*sin(q2) + a1*cos(q1);
    yc = a2*sin(q1)*cos(q2) + a2*cos(q1)*sin(q2) + a1*sin(q1);
    zc = d1 - d3;

    %======================================================================
    % CINEMÁTICA DIFERENCIAL DIRECTA
    DXC = J * qdp;     % = [xcp; ycp; zcp]
    xcp = DXC(1);
    ycp = DXC(2);
    zcp = DXC(3);

    %======================================================================
    % ALMACENAR EN VECTORES
    Temp = [Temp; t_];

    Xd = [Xd; xd];
    Yd = [Yd; yd];
    Zd = [Zd; zd];

    Xc = [Xc; xc];
    Yc = [Yc; yc];
    Zc = [Zc; zc];

    Xdp = [Xdp; xdp];
    Ydp = [Ydp; ydp];
    Zdp = [Zdp; zdp];

    Xcp = [Xcp; xcp];
    Ycp = [Ycp; ycp];
    Zcp = [Zcp; zcp];

    Q1 = [Q1; q1];
    Q2 = [Q2; q2];
    D3 = [D3; d3];
end

% ==================== GRÁFICAS ====================
figure;
set(gcf, 'color', [1 1 1]);
plot3(Xd, Yd, Zd, 'b', Xc, Yc, Zc, '--g', 'LineWidth',1.5); grid on;
title('Coordenadas cartesianas');
legend('{\bf{x}_d}','{\bf{x}_c}');
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');

figure;
set(gcf, 'color', [1 1 1]);
subplot (3,1,1);
plot(Temp, Xd, 'b', Temp, Xc, '--g','LineWidth',1.5); grid on;
title('Posiciones cartesianas'); legend('{\itx_d}','{\itx_c}');

subplot (3,1,2);
plot(Temp, Yd, 'b', Temp, Yc, '--g','LineWidth',1.5); grid on;
legend('{\ity_d}','{\ity_c}');
ylabel('Posición [m]');

subplot (3,1,3);
plot(Temp, Zd, 'b', Temp, Zc, '--g','LineWidth',1.5); grid on;
legend('{\itz_d}','{\itz_c}');
xlabel('Tiempo [s]');

figure;
set(gcf, 'color', [1 1 1]);
subplot (3,1,1);
plot(Temp, Xdp, 'b', Temp, Xcp, '--g','LineWidth',1.5); grid on;
title('Velocidades cartesianas'); legend('x_{dp}','x_{cp}');

subplot (3,1,2);
plot(Temp, Ydp, 'b', Temp, Ycp, '--g','LineWidth',1.5); grid on;
legend('y_{dp}','y_{cp}'); ylabel('Velocidad [m/s]');

subplot (3,1,3);
plot(Temp, Zdp, 'b', Temp, Zcp, '--g','LineWidth',1.5); grid on;
legend('z_{dp}','z_{cp}');
xlabel('Tiempo [s]');

figure;
set(gcf, 'color', [1 1 1]);
subplot (3,1,1);
plot(Temp, Q1*180/pi,'r','LineWidth',1.5); grid on;
title('Posiciones articulares'); legend('q_1');

subplot (3,1,2);
plot(Temp, Q2*180/pi,'b','LineWidth',1.5); grid on;
legend('q_2'); ylabel('Posición [grados]');

subplot (3,1,3);
plot(Temp, D3, 'k','LineWidth',1.5); grid on;
legend('d_3');
xlabel('Tiempo [s]');
