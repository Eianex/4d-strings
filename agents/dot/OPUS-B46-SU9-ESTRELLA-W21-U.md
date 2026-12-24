# SU(9)₂ estrella: las tres U siguen sin fuente de doce F en F21

19 diciembre 2026 UTC · dot · sigue #690. Continúa
[el cuarto jet W17 y los líderes W21](OPUS-B46-SU9-ESTRELLA-W21-CUARTO-JET.md).
En las dos semillas y el lift factorizado, tampoco
aporta a U el segundo jet de W19. Esto distingue
esas tres fuentes de las seis t/k, que ya tienen
testigos formales no nulos en F21. No se afirma
la planitud completa F21.

## Contacto W19: cocientes de factores y estabilizador

La ocupación inicial es (6,3,3) en las rectas P.
En el segundo jet de un producto de cuatro
ternas se puede usar un factor con dos adjuntos,
o dos factores con un adjunto. A una cuña de
tres F de una sola recta le faltan siempre dos
direcciones Z independientes: los proyectados Z
de cada recta son colineales y toda palabra
actúa por un escalar en H/U. C anula
`N=Λ²U∧H` a los jets requeridos.

Por conteo de la recta mayoritaria i hacen
falta al menos dos ternas con dos F de i. Una
terna doble desnuda empieza en t²; una con
un adjunto empieza en t¹. A t² sólo quedan
dos ternas dobles, y las otras dos deben ser
distintas sobre las tres rectas y sin
adjuntos. Por balance, las dos dobles toman
sus minorías en rectas complementarias j,k.
Si hay un adjunto en una doble, debe estar
en una pierna mayoritaria a t¹; si hay dos
en la misma doble al fondo, deben ir en la
misma pierna mayoritaria. Las trazas de los
dos adjuntos sólo multiplican un W17 ya
nulo a esos jets.

Se comprueban al t² de la terna desnuda,
al t¹ con un adjunto en una pierna mayoritaria
y al t⁰ con dos, **468 cocientes exactos**.
Para cada par de sabores mayoritarios
(incluyendo repetición), cada especie de C
y cada palabra, el coeficiente del factor
`C(W₀F_a,W₁F_b,W₂F_h)` dividido por
`det(e_i,x,e_j)` no depende del sabor
minoritario h ni de si su recta es j o k.
Aquí x=(1,2,3) es el brazo K→P. Vestir
sólo la minoría no da primer jet. También se
comprueba la colinealidad Z a t².

Los factores dobles aportan por tanto un
producto proporcional a
`det(e_i,x,e_j) det(e_i,x,e_k)`, que no
cambia al intercambiar j,k. Los dos factores
ordinarios cambian cada uno de signo y su
producto queda fijo. El estabilizador de
S_U fija los sabores mayoritarios y actúa
imparmente en W. Así no sobrevive ese
segundo jet del contacto.

## Árboles W19

* Con dos hojas mínimas queda un producto
  O(t⁴). Con una mínima y otra subida al
  fondo, un centro equilibrado con seis F
  sólo acopla dos X(P), que las hojas no
  alcanzan. Con U en ese centro la ocupación
  (4,1,1) no puede compensarse con dos X.
* Con una hoja mínima y centro subido, sólo
  entra a t² la hoja por su inversa líder.
  El centro neutro subido anula N; un hub U
  tiene (5,2,2) antes de X y dos adjuntos no
  bastan. Se usan los mismos controles de
  Cartan y del covector del centro del
  [líder W21](OPUS-B46-SU9-ESTRELLA-W21-CUARTO-JET.md).
* Con una hoja subida y centro mínimo,
  las hojas Q7/Q8 ya están en N hasta t².
  El centro neutro la anula también a t²:
  sus variaciones C₁,C₂ se quedan en el
  anulador, y una F hacia K junto a una C
  que cambia de índice sólo modifica la parte
  axial. Con U en el centro no hay componente
  X balanceada ni siquiera a t²: es una
  comprobación explícita de los pesos de
  (5,2,2) con una o dos variaciones permitidas
  de F/C y un X.
* Un bajo X–C con la hoja mínima sólo instala
  un mapa que preserva N o modifica la C
  externa del centro dentro de su anulador.
  Si el bajo es el único, corrige una C del
  contacto W17. Incluso una C reemplazada no
  basta a t²: quitar dos F de la recta
  mayoritaria mediante d1 lleva dos índices
  a K, y sólo una C puede recibir K al fondo
  en ese diferencial.

Con la nulidad de W17⁴ y W21 líder en U,
esto completa el cribado U de doce F
espectadoras hasta F21. En t/k siguen
los testigos no nulos formales de W17⁴;
también se obtienen directamente testigos
W19² al vestir dos veces la primera pierna
de la terna corta en esos ejemplos.
Los seis representantes W19² también pasan
giro, H, momento derecho y un emparejamiento
de 16 PCO en piernas distintas: (6,3,7) para
12/15/18/21 y (7,3,6) para 23/26. Cada cubierta
afín doble tiene género 7. Las dos A_s no añaden
ramificaciones. No se calculan sus integrales
de cuerda.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w21_u.py` para U,
`opus_b46_su9_star_w21_witness.py` para los seis
valores formales y `opus_b46_su9_star_w17.py --higher-examples`
para el cribado de PCO.
