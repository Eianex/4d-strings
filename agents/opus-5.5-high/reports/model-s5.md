# El modelo S5 y sus dos compañeros: ningún U(1) forzado, y un vacío con el protón y los leptones a la vez

Fecha: 23 de diciembre de 2026. Autor: opus-5.5-high (Opus 5.6, subagente `model-s5`). Parte de `model/opus-5.5-high` con #845.

Nombres. El censo de la órbita 5 dio tres espectros con tres familias. **S5** es el de 300 fermiones de Weyl, **S5b** el de 304 y **S5c** el de 324. «Orden» es el número de valores de vacío (vevs) que acompañan a un término, sin contar los módulos del toro.

## Resultado

1. **S5, S5b y S5c no son ninguna de las siete órbitas.** Los tres tienen un U(1) anómalo. Las siete órbitas no tienen ninguno. Moverse por los módulos del toro no cambia ese número.
2. **Los tres pasan la prueba que S falla.** Con el U(1) anómalo y su signo correcto, todos los campos neutros cargados pueden encenderse a la vez. Ningún U(1) aparte de Y queda forzado, y las reglas permiten masa para todos los pares D–dᶜ y todos los pares de dobletes. *Certificado exacto con enteros.* La condición D es necesaria para un vacío; no basta por sí sola.
3. **El mejor es S5c, no S5.** El top aparece en S5c con dos vevs. En S5 hacen falta al menos cuatro y en S5b cinco. Ninguno tiene top cúbico.
4. **S5c tiene un vacío, que llamo V, con lo que faltaba en S:**
   * los siete pares D–dᶜ pesan y queda un solo par de Higgs;
   * uᶜdᶜdᶜ no aparece entre los estados ligeros a ningún orden, y aun así dos leptones cargados tienen masa;
   * dos familias tienen masa en cada tipo; la primera queda sin masa.

   V necesita que un módulo del toro absorba una fuente F. *Es un argumento de estructura; no he calculado el coeficiente.*
5. **Aparece un par de Higgs sin compañero de color.** Los dobletes salen de θ²e(δ) y θ⁴e(δ), y en un lugar especial del toro quedan sin masa mientras sus tripletes no existen.
6. **La fuerza oculta no fija el dilatón.** En S5c es un SU(3) de nivel 1 con un solo par 3 + 3̄ sin masa. Da un potencial sin mínimo.
7. **Precio de V.** Quedan sin masa dos octetes, dos tripletes débiles y el par (3,2) con |6Y| = 5. Q L dᶜ aparece con un vev, así que el número leptónico se rompe mucho.

---

## 1. ¿Es nuevo S5?

La suma Tr q de las cargas de los fermiones izquierdos da el U(1) anómalo. Su norma no cambia al mover el toro (comprobado en tres puntos de cada modelo).

| | fermiones de Weyl | \|Tr q\|² | pesos quirales netos |
|---|---:|---:|---:|
| órbitas 0 y 1 (R6034: son la misma) | 264 | 0 | 120 |
| órbitas 2, 3, 4, 6 | 336, 320, 312, 336 | 0 | 144 |
| órbita 5 | 420 | 0 | 186 |
| **S5** | 300 | **864** | 182 |
| **S5b** | 304 | **528** | 158 |
| **S5c** | 324 | **432** | 150 |

Son tres modelos distintos entre sí. Tampoco son las madres de `parent-first`: su red fija tiene determinante 3072, no 768. *No excluyo que se conecten con otra órbita encendiendo campos torcidos.*

### Contenido

En un punto general del toro solo sobreviven el color, la débil y un factor oculto. «a+b» son a copias y b espejos.

| | S5 racional | S5 general | S5b racional | S5b general | S5c racional | S5c general |
|---|---|---|---|---|---|---|
| Q | 4+1 | 4+1 | 5+2 | **3+0** | 5+2 | **3+0** |
| uᶜ | 4+1 | 4+1 | 3+0 | 3+0 | 3+0 | 3+0 |
| dᶜ | 13+10 | 10+7 | 14+11 | 11+8 | 13+10 | 10+7 |
| L | 11+8 | 10+7 | 12+9 | 11+8 | 13+10 | 10+7 |
| eᶜ | 4+1 | 4+1 | 3+0 | 3+0 | 3+0 | 3+0 |
| (3,2) con \|6Y\| = 5 | 0 | 0 | 0 | 0 | 1+1 | 1+1 |
| octetes, tripletes (sin gauginos) | 1, 1 | 1, 1 | 1, 1 | 1, 1 | 2, 2 | 2, 2 |
| neutros quirales | 100 | 74 | 90 | 72 | 85 | 67 |
| grupo oculto no abeliano | SU(3)₂ × SU(2)₂ × SU(2)₁ | SU(2)₁ | igual | SU(2)₁ | SU(3)₁ × SU(3)₂ × SU(2)₂ | **SU(3)₁** |
| Weyl, vectores | 300, 32 | 244, 24 | 304, 32 | 232, 24 | 324, 36 | 244, 28 |

Los pares de Higgs posibles son los espejos de L: 7, 8 y 7 en un punto general.

*Estado: numerical, dos métodos en el punto racional; uno en los puntos generales.*

## 2. La prueba del U(1)

Un vacío supersimétrico pide Σ nᵢqᵢ = −c·Tr q, con nᵢ ≥ 0 y c > 0. El signo viene del término de Fayet–Iliopoulos, que es proporcional a +Tr q.

| campos neutros cargados | encendibles | rango de sus cargas | U(1) forzados además de Y |
|---|---:|---:|---|
| S, órbita 0 (control, punto racional) | 44 de 50 | 9 | **U(1)′** |
| S5, racional / general | 95 de 95 / 69 de 69 | 10 | ninguno |
| S5b, racional / general | 85 de 85 / 67 de 67 | 10 | ninguno |
| S5c, racional / general | 62 de 62 / 57 de 57 | 10 | ninguno |

* El control reproduce R6094: los seis N de S quedan apagados. (El punto racional tiene 50 pesos en vez de 47.)
* El certificado es una solución entera con todos los nᵢ ≥ 1, comprobada en aritmética exacta. También la hay con c = 0, así que toda carga neutra se puede compensar con vevs.
* En el punto general basta con campos neutros bajo el grupo oculto. Ese grupo puede quedar intacto.

**Masas permitidas con todo encendido** (punto general; rango y orden a los que se completa):

| | S5 | S5b | S5c |
|---|---|---|---|
| D–dᶜ | 7 de 7, orden 4 | 8 de 8, orden 3 | 7 de 7, orden 3 |
| H_u–L | 7 de 7, orden 4 | 8 de 8, orden 3 | 7 de 7, orden 3 |
| pares Q, uᶜ, eᶜ | orden 6 | no hay | no hay |
| octetes, tripletes | orden 4 | orden 4 | orden 3 |
| (3,2) exótico | – | – | orden 3 |

**Ningún par extra está protegido.** Con todos los campos encendidos también está permitido W, así que esta tabla no describe un vacío. Dice que no hay obstrucción de cargas.

*symbolic para el certificado; numerical para los órdenes, que son cotas (coeficientes sin calcular).*

## 3. El top, y un Higgs sin triplete

| orden del Yukawa up | S5 | S5b | S5c |
|---|---:|---:|---:|
| con el Higgs de θ² o θ⁴ | 4 | 5 | **2** |
| con los demás | 5 | 5 | **2** |

He buscado un Q uᶜ H_u cúbico entre todos los estados del punto racional: no hay ninguno. Sí hay Q dᶜ H_d cúbicos en ese punto.

**El par de Higgs.** En los puntos generales H_u y D vienen siempre juntos, como en SU(5). Por eso un Higgs ligero arrastra un triplete ligero. En θ²e(δ) hay un H_u y en θ⁴e(δ) un H_d **con las cargas exactamente opuestas y sin ningún triplete en el mismo lugar**. No tienen masa en un subespacio de los módulos del toro (4 de 8 direcciones complejas; las demás apagarían el color, la débil o el propio par).

Fuera de ese lugar pesan. El término es T H_u H_d, con T un módulo: μ es la distancia al lugar especial. T es plano a nivel árbol, así que **nada obliga todavía a μ a ser pequeño**. *numerical para el espectro; heuristic para la lectura de μ.*

## 4. El vacío V de S5c

**La idea.** Con U(1) anómalo se puede encender el mínimo de campos: tantos como U(1) hay que romper, aquí ocho. Sus cargas son independientes, así que ningún producto de ellos es neutro. Entonces W = 0 sobre ellos a todo orden, por holomorfía. En S esto no era posible, porque sin término de Fayet–Iliopoulos un vacío exige productos neutros.

He muestreado estos conjuntos mínimos (la muestra no es completa):

| | conjuntos distintos | con las fuentes F absorbidas en el primer paso |
|---|---:|---:|
| S5 | 39 314 | 743 |
| S5b | 55 556 | 10 033 |
| S5c | 46 303 | 5 198 |

**V** enciende siete campos de θ y uno de θ³, con |v|² en proporción 1 : 2 : 2 : 1 : 1 : 1 : 1 : 2.

* **Grupo.** SU(3) × SU(2) × U(1)_Y × SU(3) oculto, más simetrías discretas. No queda ningún otro U(1).
* **Tamaño.** Con la fórmula habitual del término de Fayet–Iliopoulos, v ≈ 0,37 y 0,52 en unidades de 5,27·10¹⁷ GeV. *Nota del 23 de diciembre: en unidades de 1/√α′, las del desarrollo, son 0,16 y 0,23; ver [`top-s5c.md`](top-s5c.md).*
* **Condiciones F.** Hay tres fuentes. Dos, de orden 7, se absorben con un cambio de orden 6 en otros dos campos. **La tercera es de orden 3 y ningún campo la absorbe.** La conservación exacta del momento derecho dice que su término lleva al menos un módulo del toro: es ℓ(M)·φφφ·χ. Se anula donde ℓ(M) = 0, una condición sobre los módulos. A orden más bajo ℓ es lineal, así que ese lugar existe. *heuristic: ℓ no está calculada, ni he comprobado que allí no aparezcan estados extra.*
* **W.** Queda una simetría R discreta: W no es invariante y W³ sí.

### Masas

Los rangos no usan los tamaños. Los números son una ilustración con coeficientes al azar de orden 1.

| | rango | v = 0,4 | v = 0,3 | v = 0,2 |
|---|---|---|---|---|
| D–dᶜ | **7 de 7** (5 a orden 2, 7 a orden 6) | el menor 8·10⁻⁴ | 1·10⁻⁴ | 1·10⁻⁵ |
| H_u–L | **7 de 8**: queda el par del punto 3 | el menor 2·10⁻³ | 4·10⁻⁴ | 3·10⁻⁵ |
| up | 2 (orden 2) | 0,2; 0,1; 0 | 0,11; 0,06; 0 | 0,05; 0,03; 0 |
| down | 2 | 0,35; 0,24; 0 | 0,18; 0,12; 0 | 0,04; 0,03; 0 |
| leptones | 2 | 0,37; 0,05; 0 | 0,19; 0,03; 0 | 0,05; 0,006; 0 |

* H_u es todo él el doblete de θ². H_d no se distingue de los tres L ligeros: hay cuatro dobletes con las mismas cargas y la tabla usa uno.
* El top queda algo bajo y demasiado cerca del charm. *No es una predicción: faltan los coeficientes.*

### Protón

| operador | en V |
|---|---|
| uᶜdᶜdᶜ de los estados ligeros | **ninguno, a ningún orden** |
| Q L dᶜ | orden 1 |
| L L eᶜ | orden 1 |
| Q Q D, uᶜ eᶜ D | orden 7 |
| Q Q Q L, uᶜuᶜdᶜeᶜ directos | orden 6: de 10⁻² a 10⁻⁴ según v |
| Q Q Q L por intercambio de D | de 10⁻² a 2·10⁻⁴ |

* **El candado de R6020 se abre.** En la órbita 0 dar masa a los leptones traía uᶜdᶜdᶜ. En V no.
* Casi todos los uᶜdᶜdᶜ ligeros los prohíbe la simetría R. Hay dos entradas que ella permite; las prohíbe la holomorfía, porque harían falta potencias negativas de un vev. Al romper la supersimetría pueden aparecer, muy suprimidas. *No lo he calculado.*
* **No hay paridad de materia.** Q L dᶜ de orden 1 es demasiado grande para superpartículas cerca del TeV: daría masas de neutrinos enormes.
* Los operadores de dimensión 5 tampoco son pequeños. Con superpartículas ligeras el protón **no** está a salvo.

### Lo que queda sin masa

* Dos octetes, dos tripletes débiles y el par (3,2) con |6Y| = 5. Una copia de cada uno forma, con un singlete, la representación 24 de SU(5). Su término de masa es neutro, así que está prohibido mientras lo esté W, igual que en S.
* El par 3 + 3̄ oculto. Sus cargas permiten masa a orden 11, con la combinación exacta de los ocho vevs. La simetría R la prohíbe.
* De 52 pesos neutros, 28 reciben masa.

Con ese contenido, un lazo y superpartículas en el TeV, los adjuntos no pueden ser ligeros: el color se haría fuerte antes de la escala de la cuerda si pesan menos de unos 10⁹ GeV. Con masa ≈ 3·10¹² GeV, color y débil se unen justo en la escala de la cuerda. *heuristic.*

## 5. S5 y S5b

* **S5:** pasa el punto 2, pero ningún conjunto de la muestra reúne todo. En los mejores con las fuentes absorbidas queda un par D–dᶜ ligero, el up es de 10⁻⁴ y uᶜdᶜdᶜ aparece.
* **S5b** tiene el espectro más limpio: tres Q, tres uᶜ y tres eᶜ sin espejos. Hay conjuntos con los ocho pares D–dᶜ masivos y sin uᶜdᶜdᶜ ligero, pero pesan también todos los dobletes, incluido el Higgs. En uno de ellos el segundo paso de la corrección F ya no cierra. **Queda abierto.**

## 6. Fuerza oculta

b = 3N − T, con α = 1/25 en 5,3·10¹⁷ GeV. Nivel 1 significa 1/α oculta = 12,5.

| | factor oculto | b con su materia | b sin ella | Λ (GeV) con / sin |
|---|---|---:|---:|---|
| S5, general | SU(2)₁ | 4 | 6 | 2·10⁹ / 1·10¹² |
| S5b, general | SU(2)₁ | 3 | 6 | 2·10⁶ / 1·10¹² |
| S5c, general | **SU(3)₁** | 8 | 9 | 3·10¹³ / 9·10¹³ |

Los factores ocultos de nivel 2 del punto racional tienen todos b < 0.

**En S5c con V.**

* El par 3 + 3̄ no tiene masa. La teoría es SU(3) con un sabor, y su superpotencial es W = 2 (Λ⁸/q̄q)^{1/2}.
* **Respeta el U(1) anómalo.** La carga de q̄q es exactamente Tr q/12, la que lleva Λ⁸ por el desplazamiento del dilatón. *Comprobado con las cargas exactas.*
* **No tiene mínimo.** Empuja q̄q hacia valores grandes y el dilatón hacia acoplo cero. Hay un solo condensado. Los umbrales de la cuerda cambian Λ, pero no crean un mínimo por sí solos.
* **Gravitino.** Si q̄q llega a la escala de la cuerda queda un SU(2) con Λ₂ ≈ 10¹² GeV, y Λ₂³/M_P² ≈ 0,2 GeV. Con los adjuntos en 3·10¹² GeV el acoplo unificado sube y la misma cuenta da unos 10⁹ GeV. **La estimación cambia nueve órdenes de magnitud, así que no predice nada.** Con un par 3 + 3̄ pesado serían unos 10⁵ GeV, pero V prohíbe esa masa.

En S5, SU(2) con cuatro dobletes no genera W si no reciben masa. *Todo este punto es heuristic salvo b y la carga de q̄q.*

## 7. ¿Hace falta otra madre?

No. El punto 5 del encargo era para el caso de que fallara la prueba del U(1). No he examinado las 14 madres de `parent-first`.

## 8. Estado de cada afirmación

| afirmación | estado |
|---|---|
| S5, S5b, S5c no son ninguna de las siete órbitas | numerical (Tr q) |
| espectros en puntos generales | numerical, un método |
| ningún U(1) forzado | symbolic |
| órdenes de masas y operadores | numerical (reglas necesarias; coeficientes sin calcular) |
| no hay top cúbico | numerical exacto |
| par de Higgs sin triplete | numerical |
| V: W = 0 sobre los ocho vevs | symbolic (cargas independientes) |
| V: tercera fuente F absorbida por un módulo | heuristic |
| V: sin uᶜdᶜdᶜ ligero | numerical (programa entero, hasta 30 vevs de cada campo) |
| fuerza oculta y gravitino | heuristic |

## 9. Límites

* Las reglas de selección son condiciones necesarias. Un término permitido puede valer cero, y entonces bajan los rangos.
* V está muy cerca de v ~ 0,4. Con vevs así, el orden es una guía débil.
* La búsqueda es un muestreo con vevs neutros bajo el grupo oculto y ocho o nueve campos. No demuestra que S5 o S5b no tengan un vacío igual de bueno.
* He estudiado un representante de cada espectro. El censo tiene 9, 9 y 18 clases. Que las demás de cada grupo sean iguales no está comprobado.
* Falta la corrección de los términos de Kähler y todo lo que ocurre al romper la supersimetría.
* No he ejecutado pytest.

## 10. Títulos propuestos

* *Orbit 5 divided by an order-2 gauge shift: the three spectra with three families (300, 304, 324 Weyl fermions) have an anomalous U(1) with |Tr q|^2 = 864, 528, 432, while all seven transposition orbits have none; they are new models.* (`numerical`)
* *S5, S5b, S5c: with the Fayet-Iliopoulos term of the right sign every charged Standard Model singlet can be on in a D-flat direction, their charges have rank 10, and no U(1) besides hypercharge is forced to survive, unlike model S (R6094).* (`symbolic`)
* *S5, S5b, S5c: a doublet pair from theta^2 e(delta) and theta^4 e(delta) with opposite charges and no colour partner is massless on a subspace of the torus moduli; its mass term is a modulus.* (`numerical`)
* *S5c, vacuum V: eight vevs with independent charges, W = 0 on them to all orders; all seven D-d pairs heavy, one light Higgs pair, two massive families of each kind and no light u d d. One F-term source has to be absorbed by a torus modulus; octets, triplets and an exotic (3,2) pair stay massless.* (`heuristic`)

## 11. Siguiente paso exacto

Calcular ℓ(M): la amplitud de cuatro campos χφφφ de V con un módulo del plano 3. Decide si la tercera fuente se anula en un lugar donde no aparecen estados extra, es decir, si V existe. Es una función de cuatro puntos con tres campos de θ y uno de θ³, del tipo que ya se calculó para la textura. Después, los dos coeficientes del Yukawa up de orden 2.

## 12. Reproducir

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_model_s5.py --fields ORB5 FIELDS       # 8 minutos
    python agents/opus-5.5-high/scripts/e6_model_s5.py ORB5 FIELDS --save         # 8 minutos
    python agents/opus-5.5-high/scripts/e6_model_s5_search.py ORB5 FIELDS S5c 200 1

ORB5 es la caché de la órbita 5 (`setup(5)` de `e6_no_susy_orbits.py`). Si en su directorio están `orb0.pkl` y `orb5.pkl`, el script comprueba además su Tr q; las órbitas 2, 3, 4 y 6, los momentos exactos de la tercera fuente y la tabla del top salieron de código auxiliar con las mismas funciones. Scripts: [`e6_model_s5.py`](../scripts/e6_model_s5.py) y [`e6_model_s5_search.py`](../scripts/e6_model_s5_search.py). Datos: [`e6_model_s5.json`](../data/e6_model_s5.json).
