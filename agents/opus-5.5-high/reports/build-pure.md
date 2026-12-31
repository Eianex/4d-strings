# build-pure · Una fuerza oculta sola, sin materia

**En curso. Esta parte está escrita a mano antes de contar ninguna cuerda.**

## 1. Sin materia, no hay anomalía

La anomalía de un U(1) es la misma, salvo su nivel, vista por cada fuerza (`literature`: anomalía universal). Si una fuerza oculta sencilla no tiene ninguna materia, su parte es cero. Entonces lo es la de todas: **una fuerza oculta sin materia basta para que la cuerda no tenga carga anómala.** No hay que pedirlo aparte. Al revés no vale: sin carga anómala puede haber materia oculta con pareja.

## 2. Los estados sin girar: qué giros dejan una fuerza pura

Sea B un bloque sencillo de la red izquierda (E8, E6, D4…). Cada raíz α de B recibe una fase del desplazamiento, que es un carácter χ(α) del grupo de giros. Hay tres destinos:

- χ = 0: la raíz es un bosón de fuerza.
- χ igual a la fase de uno de los tres planos, o a su opuesta: la raíz es materia.
- cualquier otra χ: la raíz **desaparece**, ni fuerza ni materia.

*Enunciado* (`symbolic`). Sea H una fuerza sencilla que queda dentro de B. Las raíces de B que sienten H generan todo B. Si ninguna es materia, todos los caracteres que usa B están generados por caracteres que «desaparecen».

Consecuencias para giros con supersimetría N = 1:

| Giro | Caracteres que desaparecen | Qué puede romper B sin dejar materia |
|---|---|---|
| Un tercio, (1,1,1)/3 | ninguno | nada: B queda entero |
| Un sexto, (1,1,2)/6 | 1/2 | solo un corte de orden dos |
| Un sexto, (1,2,3)/6 | ninguno | nada |
| Dos medias vueltas | ninguno | nada |
| **Dos tercios, (1,1,1)/3 y (0,1,2)/3** | **los dos del segundo giro solo** | **un corte de orden tres** |

En la última fila hay nueve caracteres: 1 es fuerza, 6 son los tres planos y sus opuestos, y 2 sobran. Esos 2 son el segundo tercio.

*Comparación con y sin el 3.* Con el primer tercio solo, B no se puede romper sin crear materia. Al añadir el segundo, sí. Con dos medias vueltas no ocurre nunca: 1 + 6 opuestos ya llenan los cuatro caracteres (los opuestos coinciden y son 3). **Limpiar la fuerza oculta por giros es, en los estados sin girar, un efecto del segundo 3, o del 1/2 dentro del sexto (1,1,2).**

Una línea (una traslación, no un giro) da caracteres propios que tampoco coinciden con ningún plano. Rompe B sin dejar materia, sea de orden dos o tres.

## 3. Qué tamaño queda

Se busca k × C entre 5 y 8,4. Un corte de orden tres sobre un bloque deja (la mayor fuerza sencilla manda en el freno):

| Bloque | Cortes de orden tres | C de la mayor |
|---|---|---|
| E8 | E7, SO(14), SU(9), E6 × SU(3) | 18, 12, 9, 12 |
| E6 | SO(10), SU(6), SO(8), SU(5) × SU(2), SU(3)³ | 8, **6**, **6**, 5, 3 |
| D4, SO(8) | entero; SU(4), SU(3), SU(2)³ | **6**; 4, 3, 2 |
| A5, SU(6) | entero; SU(5), SU(4) × SU(2)… | **6**; 5, 4 |

Así que un solo 3 sobre E8 no basta (mínimo C = 9). Hacen falta **dos cortes de orden tres sobre E8**, por ejemplo E8 → E6 × SU(3) → SO(8), o uno sobre E6. Con un corte de orden dos, E8 deja E7 o SO(16): C = 18 o 14.

- *Una copia, k = 1:* SU(6) o SO(8). Posible desde E6 con un corte, o desde un bloque D4 o A5 sin cortar.
- *Dos copias, k = 2:* SU(3) sola. Posible desde E6 → SU(3)³ o un bloque A2.
- *Tres copias, k = 3:* SU(2). Un corte de orden tres sobre D4 deja SU(2)³.

## 4. Los estados girados

Un estado girado sin masa tiene una norma izquierda fija: 4/3 si giran los tres planos un tercio, 14/9 si giran dos. Un estado que siente H gasta al menos la norma de su peso: 1 para SO(8), 5/6 para el 6 de SU(6), 2/3 para el 3 de SU(3), 4/3 para el 27 de E6.

**La materia girada desaparece si el resto del desplazamiento gasta el hueco:** más de 1/3 en los tres planos y más de 5/9 en dos, para SO(8). Es una condición sobre el lado visible. *No hay contradicción a la vista con tener familias:* las familias piden una norma, no la prohíben.

**Predicción antes de contar** (`conjecture`): existe, con dos giros de un tercio, k = 1 y SO(8) o SU(6); y no existe con (1,1,1)/3 solo, salvo que el bloque oculto sea ya D4 o A5.
