# Modelo B · la masa del espejo y el top en el soporte estricto

18 diciembre UTC, sesión 00:07. #605, #612. Puntas al comenzar:
main 1ddcafb6, dev 1b08d524, Astra 67d5654c, Opus c11bf13,
dot 885fa2c; integración89 bd609ea (incluye front-a-8).
Se ha revisado #606 (R1370–R1376, R1440–R1445). El estudio
sigue el nuevo soporte estricto [de 15 componentes](OPUS-B-VACIO-GAUGE.md),
no los barridos de vacíos A/B/C de Opus. Pin de spectrum y
R1160: 397ee03.

## 1. Criba de masas a todos los órdenes

Para cada par de materia conjugada fijamos una componente
visible. En el soporte, M tiene rango 14 y núcleo
k=(0,1,1,0,1,1,1,-2,0,0,0,1,0,0,0), de modo que cada suma de
pesos a compensar da, como máximo, un segmento acotado
n=n0+t k. Se enumeran exactamente sus puntos enteros no
negativos; se comprueba giro, R y balances H/Cartan/OPE.
La parametrización es completa: al ser k primitivo, el
denominador de t para n entero divide el mínimo común
múltiplo de los denominadores de n0 (identidad de Bézout).
No hay corte arbitrario en el grado.

| clase visible | copias, espejos | rango máximo de patrón después de criba | rango de patrón cúbico |
|---|---:|---:|---:|
| Q | 4, 1 | 1 | 0 |
| u | 7, 4 | 0 | 0 |
| d | 17, 14 | 8 | 5 |
| e | 14, 11 | 4 | 0 |
| L/H_d | 10, 7 | 4 | 4 |

Los rangos de patrón son **cotas superiores**, no rangos
físicos demostrados salvo la clase Q (prueba abajo) y
u (veto por R). Para u hay sólo tres candidatos gauge+giro,
todos cuárticos y vetados por R. En particular no se
reproduce aquí la afirmación de R1165 de que el doblete
extra está protegido en todos los soportes estudiados:
el soporte nuevo sí permite su masa y, como se demuestra,
su coeficiente es no nulo.

## 2. Un único término de masa Q — prueba de acoplamiento

Para la componente visible elegida, las cuatro Q son
(23,26,36,287), el espejo 8. **A todos los órdenes**
gauge+giro deja sólo la siguiente combinación:

```
(8,287,50,233)  sectores (0,5,2,5).
```

Los últimos dos campos adquieren VEV no nulo en el soporte.
Fijamos los dos fermiones (8,287) en 0,1, el escalar 50 en
infinito, y cambiamos la imagen del escalar 233. Sólo
hay un bloque local compatible, con H de imagen +e1,
corriente raíz D4 (0,0,1,1), coeficiente de módulo cuadrado
1/2 en la normalización de [la transformación](OPUS-B-TOP-SEXTICO.md).
Los productos izquierdos, multiplicados por 36, son
(-30,-12,-30,-30,-12,-30) en el orden lexicográfico de pares.
Los derechos, incluyendo fermiones externos y ghost,
coinciden exactamente.

La integral restante es proporcional a

```
I = ∫_C d²z |z|^(-5/3) |1-z|^(-2/3)
  = π Γ(1/6) Γ(2/3) Γ(1/6) / [Γ(5/6) Γ(1/3) Γ(5/6)] > 0.
```

Converge en 0,1,infinito (a,b>0, a+b<1 para
a=1/6,b=2/3). El menor cuadrado del momento izquierdo
en cortes es 7/3>2: no hay intercambio de estado
sin masa ni taquión que restar. En el representante
Cartan no hay más bloques/fases que puedan cancelar
el único coeficiente. De modo que la masa holomorfa
de la pareja Q287–espejo es no nula a segundo orden en
los VEVs en unidades de cuerda. La simetría visible
extiende el resultado a toda la representación.
No es una predicción de su valor en GeV.

## 3. Consecuencia: el soporte estricto no da masa al top familiar

Se examinan todos los triples Q u H_u y todas sus
completaciones gauge+giro del mismo segmento. Para una
componente visible de Q hay exactamente seis:

- Tres cúbicas y tres de grado cinco, todas con Q287
  (sector 5).
- **Ninguna** con Q23,26,36 (sector 2), incluso antes
  de imponer R o los momentos derechos.

Así, al dar masa sólo a Q287 y al espejo, las tres Q
quirales que quedan no tienen Yukawa holomorfo de arriba
lineal en un doblete de Higgs, a ningún orden de esos
15 VEVs. No depende de una hipótesis de rango genérico
de las otras matrices ni de la regla R. Integrar la pareja
pesada no produce un Yukawa lineal de una Q que no tiene
ni mezcla de masa ni tal acoplamiento. Tampoco una
redefinición invertible de campos cambia la proyección
de la matriz sobre el núcleo de la masa Q.

El soporte satisface la prueba de D/F de materia, pero
**no es un vacío fenomenológico** con top masivo por
este mecanismo. No se excluyen otros soportes,
inserciones electrodébiles adicionales, interacciones no
holomorfas o física no perturbativa. El testigo de top
séxtico global hallado antes usa otros VEVs, y no rescata
este soporte.

Como datos de criba para continuar, los triples Q d H_d
permitidos después de H/Cartan tienen grados 3(4),
5(8),6(1),8(1), y los L e H_d tienen 3(2),5(16),6(3),
7(16),8(6),10(3),16(4),18(4). Algunos usan campos pesados;
no se afirman masas físicas en estas clases.

Siguiente: encontrar un soporte D/F estricto que permita
un Yukawa familiar, no sólo que elimine al espejo; o
conservar el mecanismo de singlete de familias con el
par vectorial ligero. Verificador:
`agents/dot/scripts/opus_model_b_strict_masses.py`,
src de Opus 397ee03. Pruebas dirigidas, no CI completo.
