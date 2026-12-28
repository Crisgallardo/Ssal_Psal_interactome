# CDS (nucleótidos) del surfaceome/secretoma y de los receptores (28-dic-2026)

Los mismos dos juegos, ahora en nucleótidos. Son **CDS** (del codón de inicio al de
parada), no ARNm ni genes con intrones, que es lo que sirve para clonar y para
diseñar la construcción recombinante.

Toda secuencia se tradujo y se comparó con la proteína correspondiente antes de
escribirla; las que no coinciden exactamente van marcadas en la cabecera.

## Lado patógeno — *P. salmonis*

| archivo | n | notas |
|---|---|---|
| `psalmonis_surfaceome_secretome_cds.fna` | 772 de 773 | falta `WP_155276096.1`, cuyo CDS está cortado por el borde del contig y no hay copia completa en ningún ensamble |
| `psalmonis_surfaceome_core181_cds.fna` | 181 | completo |
| `psalmonis_surfaceome_genogrupo25_cds.fna` | 25 | completo |

Origen: los archivos `*_cds_from_genomic.fna.gz` de los 58 ensambles RefSeq de los que
viene algún representante, emparejando por `protein_id`. Cabecera:

```
>WP_017376423.1 clase=MPS tipo=core-ambos f_LF89=1.000 f_EM90=1.000 L_nt=2061 L_aa=686 asm=GCF_000576045.2 gene=... location=... product="vWA domain-containing protein"
```

Siete secuencias llevan `parcial=1`: su gen queda en el borde de un contig y al CDS le
falta a lo sumo un codón. Si alguna de ellas entra en la lista corta, conviene
re-secuenciar o tomar el gen de un ensamble cerrado antes de clonar.

## Lado hospedador — *S. salar*

| archivo | n | notas |
|---|---|---|
| `ssalar_receptores_216_cds.fna` | 214 de 216 | faltan `Q8HWJ0` (MHC clase I, UBA) y `B2XBN9` |
| `ssalar_receptores_tier0_32_cds.fna` | 31 de 32 | falta `Q8HWJ0` |

Origen: la referencia cruzada de cada entrada de UniProt. Para las proteínas RefSeq
(`XP_`/`NP_`) se resolvió su ARNm (`XM_`/`NM_`) y se extrajo el CDS con ese
`protein_id`; para las entradas con registro de EMBL/GenBank se extrajo el CDS de ese
registro. La cabecera trae `fuente_nt=` con la accesión de donde salió.

Tres secuencias llevan `coincidencia=divergente(1_dif)`: el ARNm de RefSeq difiere en
un residuo del que tiene UniProt, lo que es esperable en un genoma pseudotetraploide
con anotación automática. Para clonar, manda el CDS.

### Las dos que faltan

`Q8HWJ0` y `B2XBN9` solo tienen un registro de nucleótidos antiguo (AF508864 y
EU008541) cuyo CDS anotado no corresponde a la proteína de UniProt: en el caso del
MHC clase I es un alelo distinto, y el MHC de salmón es muy polimórfico. Si necesitas
el CDS de `UBA`, conviene elegir a mano el alelo que vas a usar en vez de tomar el
primero que devuelva la base de datos.

## Reproducir

`scripts/build_cds_psalmonis.py` y `scripts/build_cds_ssalar.py` del repositorio.
