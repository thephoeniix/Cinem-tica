function y = cine_dir(q)

global l1 l2

% Cinematica directa para el robot planar
% la funcion recibe como entrada 
% q => estados del sistema         q1, q2
% como salida entrega un vector de 3x1

%Con el objetivo de acelerar el procesamiento se hacen las siguientes sustitucione 
 s1 = sin(q(1));         c1 = cos(q(1));
 s2 = sin(q(2));         c2 = cos(q(2));
 s12 = sin(q(1)+q(2));   c12 = cos(q(1)+q(2));
 
%Posicion del effector final
px = l1*c1+l2*c12;
py = l1*s1+l2*s12;

y = [px;py];