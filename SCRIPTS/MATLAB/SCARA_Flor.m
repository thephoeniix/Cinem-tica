%  ============================ Autores ============================
%  José Ángel Huerta Ríos - A01710607
%  Ricardo Sierra Roa - A01709887
%  =================================================================

% Validación de la cinemática inversa, directa y diferencial del robot
% SCARA de 3 gdl mediante trayectoria: "Flor de n pétalos"

% *******************
clc; close all; clear all;
% *******************

% Parámetros de la trayectoria (flor)
r  = 0.1;      % Radio [m]
cx = 0.3;      % Centro X
cy = 0.0;      % Centro Y
n  = 5;        % Número de pétalos
t0 = 0;        % Tiempo de inicio
tf = 20;       % Tiempo final
h  = 0.001;    % Paso de muestreo
w  = 2*pi/tf;  % Frecuencia angular

% Parámetros D-H del SCARA
a1 = 0.4;
a2 = 0.3;
d1 = 0.5;

% Para almacenar resultados
Xd=[]; Yd=[]; Zd=[];
Xdp=[]; Ydp=[]; Zdp=[];

Xc=[]; Yc=[]; Zc=[];
Xcp=[]; Ycp=[]; Zcp=[];

Q1=[]; Q2=[]; D3=[];

Temp = [];

%*******************
% BUCLE PRINCIPAL (tiempo 0 a tf)
%*******************
for t_ = t0 : h : tf
    
    % =========== Trayectoria deseada: FLOR de n pétalos ==================
    % x_d(t) = r*cos(n*w*t)*cos(w*t) + cx
    % y_d(t) = r*cos(n*w*t)*sin(w*t) + cy
    % z_d(t) = cte (aquí la dejamos en d1 - 0.1, p.ej.)
    %
    % Derivadas calculadas analíticamente:
    % xdp(t) = d/dt [r cos(n w t) cos(w t)]
    %         = -r [n w sin(n w t) cos(w t) + w cos(n w t) sin(w t)]
    % ydp(t) = d/dt [r cos(n w t) sin(w t)]
    %         = -r n w sin(n w t) sin(w t) + r w cos(n w t) cos(w t)
    
    xd  = r*cos(n*w*t_)*cos(w*t_) + cx;
    yd  = r*cos(n*w*t_)*sin(w*t_) + cy;
    zd  = (d1 - 0.1);  % Ejemplo: altura constante

    xdp = -r * [ n*w*sin(n*w*t_)*cos(w*t_) + w*cos(n*w*t_)*sin(w*t_) ];
    ydp =  r * [ -n*w*sin(n*w*t_)*sin(w*t_) + w*cos(n*w*t_)*cos(w*t_) ];
    zdp = 0;
    
    % ---------------------------------------------------------------------
    % Cinemática inversa de posición
    % ---------------------------------------------------------------------
    pb = -1;  % (+1 codo abajo, -1 codo arriba)
    D  = (xd^2 + yd^2 - a1^2 - a2^2) / (2*a1*a2);
    
    % Evitamos valores fuera de [-1,1]
    if abs(D) > 1
        D = sign(D);
    end
    
    q2 = atan2(pb * sqrt(1 - D^2), D);
    q1 = atan2(yd, xd) - atan2(a2*sin(q2), a1 + a2*cos(q2));
    d3 = d1 - zd;
    
    % ---------------------------------------------------------------------
    % Jacobiano
    % ---------------------------------------------------------------------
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
    
    % ---------------------------------------------------------------------
    % Cinemática diferencial inversa
    % [q1p; q2p; d3p] = inv(J)*[xdp; ydp; zdp]
    % ---------------------------------------------------------------------
    qdp = J \ [xdp; ydp; zdp];
    
    % ---------------------------------------------------------------------
    % Cinemática directa de posición
    % ---------------------------------------------------------------------
    xc = a2*cos(q1)*cos(q2) - a2*sin(q1)*sin(q2) + a1*cos(q1);
    yc = a2*sin(q1)*cos(q2) + a2*cos(q1)*sin(q2) + a1*sin(q1);
    zc = d1 - d3;
    
    % ---------------------------------------------------------------------
    % Cinemática diferencial directa
    % ---------------------------------------------------------------------
    DXC = J * qdp;   % = [xcp; ycp; zcp]
    xcp_ = DXC(1);
    ycp_ = DXC(2);
    zcp_ = DXC(3);
    
    % ---------------------------------------------------------------------
    % Almacenar los valores en los vectores
    % ---------------------------------------------------------------------
    Temp = [Temp; t_];
    
    Xd  = [Xd;  xd];
    Yd  = [Yd;  yd];
    Zd  = [Zd;  zd];
    
    Xdp = [Xdp; xdp];
    Ydp = [Ydp; ydp];
    Zdp = [Zdp; zdp];
    
    Xc  = [Xc;  xc];
    Yc  = [Yc;  yc];
    Zc  = [Zc;  zc];
    
    Xcp = [Xcp; xcp_];
    Ycp = [Ycp; ycp_];
    Zcp = [Zcp; zcp_];
    
    Q1  = [Q1;  q1];
    Q2  = [Q2;  q2];
    D3  = [D3;  d3];
end

% -------------------------------------------------------------------------
% GRAFICAS: Trayectoria, Posiciones, Velocidades, Articulaciones
% -------------------------------------------------------------------------

figure;
plot3(Xd, Yd, Zd, 'b', Xc, Yc, Zc, '--g', 'LineWidth', 1.5); grid on;
title('Trayectoria de la flor de n pétalos - SCARA');
legend('Trayectoria deseada','Trayectoria real','Location','Best');
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');

figure;
subplot(3,1,1);
plot(Temp, Xd, 'b', Temp, Xc, '--g', 'LineWidth', 1.5); grid on;
title('Posiciones Cartesianas'); legend('x_d','x_c');

subplot(3,1,2);
plot(Temp, Yd, 'b', Temp, Yc, '--g', 'LineWidth', 1.5); grid on;
legend('y_d','y_c'); ylabel('Posición [m]');

subplot(3,1,3);
plot(Temp, Zd, 'b', Temp, Zc, '--g', 'LineWidth', 1.5); grid on;
legend('z_d','z_c'); xlabel('Tiempo [s]');

figure;
subplot(3,1,1);
plot(Temp, Xdp, 'b', Temp, Xcp, '--g', 'LineWidth', 1.5); grid on;
title('Velocidades Cartesianas'); legend('x_{dp}','x_{cp}');

subplot(3,1,2);
plot(Temp, Ydp, 'b', Temp, Ycp, '--g', 'LineWidth', 1.5); grid on;
legend('y_{dp}','y_{cp}'); ylabel('Velocidad [m/s]');

subplot(3,1,3);
plot(Temp, Zdp, 'b', Temp, Zcp, '--g', 'LineWidth', 1.5); grid on;
legend('z_{dp}','z_{cp}'); xlabel('Tiempo [s]');

figure;
subplot(3,1,1);
plot(Temp, Q1*180/pi, 'r', 'LineWidth', 1.5); grid on;
title('Posiciones Articulares'); legend('q_1');

subplot(3,1,2);
plot(Temp, Q2*180/pi, 'b', 'LineWidth', 1.5); grid on;
legend('q_2'); ylabel('Ángulos [°]');

subplot(3,1,3);
plot(Temp, D3, 'k', 'LineWidth', 1.5); grid on;
legend('d_3'); xlabel('Tiempo [s]');

% ===================== ROTACIÓN DE LA FLOR =====================
% Rotar la flor (deseada y real) 30° en X, 45° en Y y 20° en Z.

alpha = 30*pi/180;  % Rotación alrededor de X
beta  = 45*pi/180;  % Rotación alrededor de Y
gamma = 20*pi/180;  % Rotación alrededor de Z

Rx = [ 1        0           0
       0  cos(alpha)  -sin(alpha)
       0  sin(alpha)   cos(alpha)];

Ry = [ cos(beta)  0  sin(beta)
       0          1       0
      -sin(beta)  0  cos(beta)];

Rz = [ cos(gamma) -sin(gamma)  0
       sin(gamma)  cos(gamma)  0
       0               0       1 ];

% Producto total de rotaciones sucesivas
R = Rx * Ry * Rz;

% --- Rotación con traslado al centro ---
c = [cx; cy; d1 - 0.1];  % vector columna 3x1

% Rotar trayectoria deseada
XYZ_des = [Xd'; Yd'; Zd'];
XYZ_des_centrada = XYZ_des - c;        % Trasladar centro a (0,0,0)
XYZ_rot_des      = R * XYZ_des_centrada + c;  % Rotar y volver al centro
xd_r = XYZ_rot_des(1,:);
yd_r = XYZ_rot_des(2,:);
zd_r = XYZ_rot_des(3,:);

% Rotar trayectoria real
XYZ_real = [Xc'; Yc'; Zc'];
XYZ_real_centrada = XYZ_real - c;
XYZ_rot_real      = R * XYZ_real_centrada + c;
xc_r = XYZ_rot_real(1,:);
yc_r = XYZ_rot_real(2,:);
zc_r = XYZ_rot_real(3,:);

% Graficar ambas (original y rotada)
figure;
plot3(Xd,  Yd,  Zd,   'b','LineWidth',1.5); hold on;
plot3(Xc,  Yc,  Zc,  '--g','LineWidth',1.5);
plot3(xd_r, yd_r, zd_r, 'r','LineWidth',1.5);
plot3(xc_r, yc_r, zc_r, '--y','LineWidth',1.5);
grid on;
legend('Des. Original','Real Original','Des. Rotada','Real Rotada','Location','Best');
title('Flor de 5 pétalos: Original vs. Rotada');
xlabel('X'); ylabel('Y'); zlabel('Z');
