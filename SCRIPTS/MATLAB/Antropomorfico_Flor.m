%  ============================ Autores ============================
%  José Ángel Huerta Ríos - A01710607
%  Ricardo Sierra Roa - A01709887
%  =================================================================

%Validación de la cinemática inversa, directa y diferencial del robot
%ANTROPOMÓRFICO de 3 gdl mediante trayectoria: "Flor de n pétalos"

% *******************
clc; close all; clear all;
% *******************

% PARÁMETROS de la trayectoria (flor)
r  = 0.1;  %radio [m]
cx = 0.3;  %[m]
cy = 0.0;  %[m]
n  = 5;    % número de pétalos
tf = 2.5;  % tiempo final
h  = 0.001;% Paso de muestreo
t0 = 0;

% Frecuencias
w  = 2*pi/tf;  % para la flor

% Parámetros D-H (de ejemplo, no afecta la flor)
a1 = 0.1*0;
a2 = 0.4;
a3 = 0.3;
d1 = 0.5;

% Inicializar vectores
Xd=[]; Yd=[]; Zd=[];
Xc=[]; Yc=[]; Zc=[];

Xdp=[]; Ydp=[]; Zdp=[];
Xcp=[]; Ycp=[]; Zcp=[];

Q1=[]; Q2=[]; Q3=[];
Temp=[];

%*******************
% BUCLE PRINCIPAL (tiempo 0 a tf)
%*******************
for t = t0 : h : tf

   % --- FLOR de n pétalos ---
   xd = r*cos(n*w*t)*cos(w*t) + cx;
   yd = r*cos(n*w*t)*sin(w*t) + cy;
   zd = 0.5;  % z fijo (centro en 0.5)

   % Velocidades (analítico):
   xdp = -n*r*sin(n*w*t)*w*cos(w*t) - r*cos(n*w*t)*sin(w*t)*w;
   ydp = -n*r*sin(n*w*t)*w*sin(w*t) + r*cos(n*w*t)*cos(w*t)*w;
   zdp = 0;

   %*******************
   % Cinemática inversa de posición (ejemplo)
   pb = -1; % (+1 codo abajo, -1 codo arriba).
   D  = ((zd - d1)^2 + (sqrt(yd^2 + xd^2) - a1)^2 - a2^2 - a3^2) / (2*a2*a3);

   if abs(D) > 1
       D = sign(D);
   end

   q3 = atan2(pb * sqrt(1 - D^2), D);
   q2 = atan2(zd - d1, (sqrt(xd^2 + yd^2) - a1)) - atan2(a3*sin(q3), (a2 + a3*cos(q3)));
   q1 = atan2(yd, xd);

   %*******************
   % Jacobiano (igual que tu base)
   j11 = -a3*sin(q1)*cos(q2)*cos(q3)+a3*sin(q1)*sin(q2)*sin(q3)-a2*sin(q1)*cos(q2)-a1*sin(q1);
   j12 = -a3*sin(q2)*cos(q1)*cos(q3)-a3*cos(q1)*sin(q3)*cos(q2)-a2*cos(q1)*sin(q2);
   j13 = -a3*cos(q1)*cos(q2)*sin(q3)-a3*cos(q1)*sin(q2)*cos(q3);

   j21 =  a3*cos(q1)*cos(q2)*cos(q3)-a3*cos(q1)*sin(q2)*sin(q3)+a2*cos(q1)*cos(q2)-a1*sin(q1);
   j22 = -a3*sin(q1)*sin(q2)*cos(q3)-a3*cos(q2)*sin(q1)*sin(q3)-a2*sin(q1)*sin(q2);
   j23 = -a3*sin(q1)*cos(q2)*sin(q3)-a3*sin(q1)*sin(q2)*cos(q3);

   j31 = 0;
   j32 = a3*cos(q2)*cos(q3)-a3*sin(q2)*sin(q3)+a2*cos(q2);
   j33 = -a3*sin(q2)*sin(q3)+a3*cos(q2)*cos(q3);

   J = [j11 j12 j13;
        j21 j22 j23;
        j31 j32 j33];

   %*******************
   % Cinemática diferencial inversa
   qdp = inv(J)*[xdp; ydp; zdp];

   %*******************
   % Cinemática directa
   xc = a1*cos(q1)+a2*cos(q1)*cos(q2)-a3*cos(q1)*sin(q2)*sin(q3)+a3*cos(q1)*cos(q2)*cos(q3);
   yc = a1*sin(q1)+a2*cos(q2)*sin(q1)-a3*sin(q1)*sin(q2)*sin(q3)+a3*sin(q1)*cos(q2)*cos(q3);
   zc = d1+a2*sin(q2)+a3*cos(q2)*sin(q3)+a3*cos(q3)*sin(q2);

   %*******************
   % Cinemática diferencial directa
   DXC = J*qdp;
   xcp = DXC(1,:);
   ycp = DXC(2,:);
   zcp = DXC(3,:);

   %*******************
   % Almacenar
   Temp = [Temp; t];

   Xd  = [Xd; xd];
   Yd  = [Yd; yd];
   Zd  = [Zd; zd];

   Xc  = [Xc; xc];
   Yc  = [Yc; yc];
   Zc  = [Zc; zc];

   Xdp = [Xdp; xdp];
   Ydp = [Ydp; ydp];
   Zdp = [Zdp; zdp];

   Xcp = [Xcp; xcp];
   Ycp = [Ycp; ycp];
   Zcp = [Zcp; zcp];

   Q1  = [Q1; q1];
   Q2  = [Q2; q2];
   Q3  = [Q3; q3];

end

% --- Eliminar ruido numérico en las velocidades Z ---
epsilon = 1e-10;
Zdp( abs(Zdp) < epsilon ) = 0;
Zcp( abs(Zcp) < epsilon ) = 0;


% -------------------------------------------------------------------------
% GRAFICAS: Trayectoria, Posiciones, Velocidades, Articulaciones
% -------------------------------------------------------------------------

figure;
set(gcf, 'color', [1 1 1]);
plot3(Xd, Yd, Zd, 'b', Xc, Yc, Zc, '--g','LineWidth',1.5); grid on;
title('Flor de 5 pétalos - Antropomórfico 3GDL');
legend('x_d','x_c');
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');

figure;
set(gcf, 'color', [1 1 1]);
subplot (3,1,1);
plot(Temp, Xd, 'b', Temp, Xc, '--g','LineWidth',1.5); grid on;
title('Posiciones cartesianas');
legend('x_d','x_c');

subplot (3,1,2);
plot(Temp, Yd, 'b', Temp, Yc, '--g','LineWidth',1.5); grid on;
legend('y_d','y_c');
ylabel('Posición [m]');

subplot (3,1,3);
plot(Temp, Zd, 'b', Temp, Zc, '--g','LineWidth',1.5); grid on;
legend('z_d','z_c');
xlabel('Tiempo [s]');

figure;
set(gcf, 'color', [1 1 1]);
subplot(3,1,1);
plot(Temp, Xdp,'b', Temp, Xcp,'--g','LineWidth',1.5);grid on;
title('Velocidades cartesianas'); legend('x_{dp}', 'x_{cp}');

subplot(3,1,2);
plot(Temp, Ydp,'b', Temp, Ycp,'--g','LineWidth',1.5);grid on;
legend('y_{dp}', 'y_{cp}'); ylabel('Velocidad [m/s]');

subplot(3,1,3);
plot(Temp, Zdp,'b', Temp, Zcp,'--g','LineWidth',1.5);grid on;
legend('z_{dp}', 'z_{cp}'); xlabel('Tiempo [s]');

figure;
set(gcf, 'color', [1 1 1]);
subplot (3,1,1);
plot(Temp, Q1*180/pi,'r','LineWidth',1.5);grid on;
title('Posiciones articulares');
legend('q_1 [°]');

subplot (3,1,2);
plot(Temp, Q2*180/pi,'b','LineWidth',1.5);grid on;
legend('q_2 [°]');
ylabel('Posición [Grados]');

subplot (3,1,3);
plot(Temp, Q3,'k','LineWidth',1.5);grid on;
legend('q_3 [rad]');
xlabel('Tiempo [s]');


% ===================== ROTACIÓN DE LA FLOR =====================
% Rotar la flor (deseada y real) 30° en X, 45° en Y y 20° en Z.

alpha = 30*pi/180;  % Rotación alrededor de X
beta  = 45*pi/180;  % Rotación alrededor de Y
gamma = 20*pi/180;  % Rotación alrededor de Z

Rx = [ 1          0           0
       0  cos(alpha)  -sin(alpha)
       0  sin(alpha)   cos(alpha)];

Ry = [ cos(beta)  0  sin(beta)
       0          1       0
      -sin(beta)  0  cos(beta)];

Rz = [ cos(gamma) -sin(gamma) 0
       sin(gamma)  cos(gamma) 0
       0               0      1];

% Producto total de rotaciones sucesivas
R = Rx * Ry * Rz;

% --- Rotación con traslado al centro ---
c = [cx; cy; 0.5];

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
plot3(Xd,  Yd,  Zd,  'b','LineWidth',1.5); hold on;
plot3(Xc,  Yc,  Zc,  '--g','LineWidth',1.5);
plot3(xd_r, yd_r, zd_r, 'r','LineWidth',1.5);
plot3(xc_r, yc_r, zc_r, '--y','LineWidth',1.5);
grid on;
legend('Des. Original','Real Original','Des. Rotada','Real Rotada','Location','Best');
title('Flor de 5 pétalos: Original vs. Rotada');
xlabel('X'); ylabel('Y'); zlabel('Z');
