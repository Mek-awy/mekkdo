# Mekkdo

![Mekkdo](documentation/image1.png)

**[font.mekkdo.com](https://font.mekkdo.com)** · **[The whole presentation, 49 pages, PDF](documentation/Mekkdo.pdf)**

Mekkdo is an Arabic and Latin headline typeface. It grew out of the MEKK logo: one pen of even thickness, leaning to the right, with round ends and inner corners that look bitten. Both scripts share that pen, but each keeps its own balance: Latin horizontals are a little lighter than the verticals, Arabic baselines a little heavier.

It is made for large sizes. It has full Latin capitals and lowercase.

![Weights](documentation/image2.png)

![DO dots](documentation/image3.png)

## Axes

| Axis | Tag | Range | Default |
|---|---|---|---|
| Weight | `wght` | 100 to 900 | 400 |
| Width | `wdth` | 50 to 150 | 100 |
| Optical size | `opsz` | 17 to 96 | 96 |

## Features

- Kashida: type one or more tatweel characters and the letter itself stretches, from two up to five steps.
- `ss01` Liquid: letters move closer and melt into each other. It works on Latin letters and figures, in every weight and width.
- `ss02` straight 6 and 9, `ss03` open 4, `ss04` straight E, `ss05` two-story a, `ss06` I with serifs.
- `ss07` DO dots: wherever two Arabic dots stand side by side they become a D and an O that meet at one point.
- `smcp`, `c2sc`: small capitals, with their accents.
- `case`: brackets, dashes and quotes raised for capitals. Next to capitals and figures they rise by themselves.
- `onum`, `lnum`, `tnum`, `pnum`, `zero`: old-style, lining, equal-width and proportional figures, and a slashed zero.
- `frac`, `sups`, `subs`, `numr`, `dnom`, `ordn`: fractions, small raised and lowered figures, ordinals.
- `salt`: long tails for the last letter of an Arabic word.
- Arabic marks, Persian and Urdu letters, and accented Latin letters in both cases.

## Posters

116 posters, all set in Mekkdo.

![All posters](documentation/posters/all.jpg)

<p><img src="documentation/posters/116.jpg" width="24%" alt="Mekkdo poster 116"> <img src="documentation/posters/104.jpg" width="24%" alt="Mekkdo poster 104"> <img src="documentation/posters/113.jpg" width="24%" alt="Mekkdo poster 113"> <img src="documentation/posters/84.jpg" width="24%" alt="Mekkdo poster 84"> <img src="documentation/posters/35.jpg" width="24%" alt="Mekkdo poster 35"> <img src="documentation/posters/71.jpg" width="24%" alt="Mekkdo poster 71"> <img src="documentation/posters/18.jpg" width="24%" alt="Mekkdo poster 18"> <img src="documentation/posters/81.jpg" width="24%" alt="Mekkdo poster 81"> <img src="documentation/posters/120.jpg" width="24%" alt="Mekkdo poster 120"> <img src="documentation/posters/96.jpg" width="24%" alt="Mekkdo poster 96"> <img src="documentation/posters/50.jpg" width="24%" alt="Mekkdo poster 50"> <img src="documentation/posters/56.jpg" width="24%" alt="Mekkdo poster 56"> <img src="documentation/posters/37.jpg" width="24%" alt="Mekkdo poster 37"> <img src="documentation/posters/64.jpg" width="24%" alt="Mekkdo poster 64"> <img src="documentation/posters/99.jpg" width="24%" alt="Mekkdo poster 99"> <img src="documentation/posters/82.jpg" width="24%" alt="Mekkdo poster 82"> <img src="documentation/posters/105.jpg" width="24%" alt="Mekkdo poster 105"> <img src="documentation/posters/55.jpg" width="24%" alt="Mekkdo poster 55"> <img src="documentation/posters/93.jpg" width="24%" alt="Mekkdo poster 93"> <img src="documentation/posters/78.jpg" width="24%" alt="Mekkdo poster 78"></p>

## Building

The sources are UFO files (packed, `.ufoz`) with a designspace, in `sources/`.

    pip install -r requirements.txt
    gftools builder sources/config.yaml

`sources/drawing/` holds the scripts that draw the masters. They are only needed to redraw letters by rule; the UFO files can be edited directly in any font editor. To run them:

    cd sources/drawing
    python build.py && python motion.py mdo.pkl && python assemble.py

They need numpy, numba, shapely, fonttools and ufoLib2.

The Liquid bridges were refined after that step, so the files in `sources/masters` and `sources/features.fea` are the ones to build from.

`FACE=DO OUT=some/folder python assemble.py` draws Mekkdo DO, the louder sister: every opening inside a letter is cut as a D or an O.

## Credits

Mekkdo is a project by Mohamed Mekawy and grows from his MEKK logo. No existing font was used as a source for the outlines.

## Changelog

**Version 1.010**

- Liquid: about 1,600 of the bridges between letters are redrawn. The joins are smooth at the weights in between, not only at the drawn ones.
- Thin weights: letters such as T and i, or C and 4, no longer run into each other.

**Version 1.009**

- More room between accented letters and the letters next to them.
- Liquid: every letter and figure pair now joins in the styles tested.
- Mekkdo DO: a lighter slash on ø and Ø.
- Arabic: the three dots of ݣ sit clear of most tall letters.

**Version 1.008**

- Raised dashes, brackets and guillemets get their own spacing next to capitals and figures.
- 5,400 single pairs with accents, bars, signs and hamzas measured on the finished shapes and moved apart where they came too near.
- The R of ® stays clear of its ring in the wide styles, and the eye of damma stays open in the heavy ones.
- Wider teeth before zheh.
- Mekkdo DO: openings keep an even weight in the narrow and wide styles, and ø is cut like o.

**Version 1.007**

- New setting, DO dots: every pair of Arabic dots can turn into a small D and O.
- The weights between the drawn ones are clean: every point now follows its own spot of the letter, so stroke ends stay full and round.
- M, N, Q, V, W, X, Z, v, w, x, z and the figures 2, 4 and 7 are more open in the heavy weights. Q has a new tail.
- Signs such as & @ # % $ carry the same weight as the letters.
- Dots under the line no longer touch the tail of the letter before them. Closing quotes keep clear of colons and semicolons.

**Version 1.006**

- Smoother curves in every letter, and cleaner round Arabic letters.
- The line box now holds every letter in full, from the hamza above to the dots of the final yeh.
- Letter pairs that touched now stand apart. Fractions, the ogonek, the double acute and letters with three dots are cleaner in the heavy weights.

**Version 1.005**

- New Liquid set, small capitals, old-style and slashed figures, fractions, raised and lowered figures, and five sets of alternate letters.
- Dashes, brackets and quotes sit at the height of the small letters and rise next to capitals.

**Version 1.004**

- The width axis now runs from 50 to 150, so the narrow, condensed and normal styles stay clearly apart in font menus.

**Version 1.003**

- Real lowercase Latin letters, with their accents and kerning.
- Every letter sits fully inside its own box, with equal room left and right.
- Even word spaces around f, j, T and y.

**Version 1.002**

- The colon also rises between Arabic figures.

**Version 1.001**

- Letters now sit centred in their own space, and capitals sit in the middle of the line.
- The colon rises between figures and after capitals.

**Version 1.000**

- First version.

## License

This Font Software is licensed under the SIL Open Font License, Version 1.1. This license is available with a FAQ at https://openfontlicense.org

The license covers the font. It does not grant any right to use the MEKK logo or brand, or the posters and photos in `documentation/`. See `documentation/image-license.txt`.
