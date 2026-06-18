% VECTOR DE PARES GRAVITACIONALES PARA EL ROBOT MANIPULADOR DE 2 GRADOS DE LIBERTAD 

function x=G(q);

global m1 m2 l1 l2 lc1 lc2 I1 I2 b1 b2 g


g1 = (m1*lc1+m2*l1)*g*sin(q(1))+m2*g*lc2*sin(q(1)+q(2));
g2 = m2*g*lc2*sin(q(1)+q(2));

     
x = [g1;g2];




