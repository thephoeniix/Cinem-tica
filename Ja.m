% JACOBIANO ANALITICO PARA EL ROBOT MANIPULADOR DE 2 GRADOS DE LIBERTAD 

function x=Ja(q)

global l1 l2

% la funcion recibe como entrada 
% q => estados del sistema         q1, q2
% p => parametros                  masa, longitud de los eslabones, inercia, fricción, etc.
% como salida entrega una matriz de 2x2

% con el objetivo de acelerar el procesamiento se hacen las siguientes sustituciones 
 s1 = sin(q(1));         c1 = cos(q(1));
 s2 = sin(q(2));         c2 = cos(q(2));
s12 = sin(q(1)+q(2));   c12 = cos(q(1)+q(2));

%Inversa del Jacobiano

  j11 = -l1*s1-l2*s12;
  j12 = -l2*s12;
  j21 =  l1*c1+l2*c12;
  j22 =  l2*c12;

x = [j11 j12;
     j21 j22];