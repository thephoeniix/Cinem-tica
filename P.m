% ==========================================================
%% === Actividad 01 - Dinámica y control de manipuladores ===
% =========== Karina Fernanda Maldonado Murillo ============
% ============= Brisa Itzel Reyes Castro ===================
% ============= Josué Aldemar Garduño Gómez ================
% ==========================================================

clear all;  % Borra el espacio de trabajo
close all;  % Cierra todas las ventanas de figuras
clc;        % Borra la ventana de comandos

% === Borrar archivos viejos de datos ===
delete *.mat

% -----------------------------------------------------------
% -- Declaramos variables globales para usarlas en .m externos
% -----------------------------------------------------------
global m1 m2 l1 l2 lc1 lc2 I1 I2 b1 b2 
global g ome r hx ky n r1 r2
global KpPD KdPD         % Ganancias para control PD
global KpPDg KdPDg       % Ganancias para control PD + g
global KpPID KiPID KdPID % Ganancias para control PID
global Kp Ki Kd 

% -----------------------------------------------------------
% -- Parámetros físicos del robot
% -----------------------------------------------------------
% Aceleración de la gravedad (m/s^2)
g = 9.81;

% Masas (kg)
m1 = 7.1956;
m2 = 1.8941;

% Longitudes de los eslabones (m)
l1 = 0.4;
l2 = 0.3;

% Distancia al centro de masa (m)
lc1 = 0.1775;
lc2 = 0.0979;

% Momentos de inercia (kg*m^2)
I1 = 0.2779;
I2 = 0.0239;

% Parámetros de fricción viscosa (N*m*s/rad)
b1 = 0.2;  
b2 = 0.1;

% -----------------------------------------------------------
% -- Parámetros de la trayectoria o de la cinemática deseada
% -----------------------------------------------------------
ome = 1.2560;  % rad/s  (ejemplo)
r   = 0.1;     % Radio para alguna trayectoria circular
hx  = 0.5;     
ky  = 0.0;
n   = 3;       % número de "pétalos" si fuese una trayectoria polar
r1  = 0.1;     
r2  = 0.033333;

% -----------------------------------------------------------
% -- Ganancias para cada esquema de control
% -----------------------------------------------------------

% Aumentamos Kp y Kd para respuesta más rápida, sin sobrepasar 0.3 s
KpPD = diag([350, 200]);  % Kp para articulación 1 y 2
KdPD = diag([60,  35]);   % Kd para articulación 1 y 2

% == Control PD + g (Con compensación gravitacional) ==
% Ligeramente más conservador que PD puro para evitar sobreesfuerzo
KpPDg = diag([400, 250]);
KdPDg = diag([70,  40]);

% == Control PID (Para seguimiento preciso de trayectoria) ==
% Incluye término integral para corregir errores acumulados
KpPID = diag([200, 150]);
KdPID = diag([40, 25]);
KiPID = diag([10, 8]);