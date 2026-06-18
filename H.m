% MATRIZ DE INERCIA PARA EL ROBOT MANIPULADOR DE 2 GRADOS DE LIBERTAD 

function D=H(q);

global m1 m2 l1 l2 lc1 lc2 I1 I2 b1 b2

% la funcion recibe como entrada 
% q => estados del sistema         q1, q2
% p => parametros                  masa, longitud de los eslabones, inercias, fricción, etc.
% como salida entrega una matriz de 2x2

%Con el objetivo de simplificar la notacion se hacen las siguientes sustituciones 
 
c2 = cos(q(2));


D11 = m1*lc1^2+m2*(l1^2+(2*l1*lc2*c2)+lc2^2)+I1+I2;
D12 = m2*(lc2^2+l1*lc2*c2)+I2;

D21 = D12;
D22 = m2*lc2^2+I2;


     
D = [D11 D12;
     D21 D22];




