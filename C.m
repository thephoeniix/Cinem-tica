% MATRIZ DE CORIOLIS PARA EL ROBOT MANIPULADOR DE 2 GRADOS DE LIBERTAD

function x=C(q,dq);

global m1 m2 l1 l2 lc1 lc2 I1 I2 b1 b2 g

% la funcion recibe como entrada 
% q  => estados del sistema         q1, q2
% dq => derivada de los estados     dq1, dq2
% p  => parametros                  masa, longitud de los eslabones, inercia, fricción, etc.
% como salida entrega una matriz de 2x2

%Con el objetivo de simplificar la notacion se hacen las siguientes sustituciones 
 s2 = sin(q(2));

dq1 = dq(1);
dq2 = dq(2);

c11 = -m2*l1*lc2*s2*dq2;
c12 = -m2*l1*lc2*s2*(dq1+dq2);
c21 =  m2*l1*lc2*s2*dq1;
c22 =  0;


x = [c11 c12 ;
     c21 c22];
   
   
   
