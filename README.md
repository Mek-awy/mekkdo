<p align="center"><a href="https://font.mekkdo.com"><img src="documentation/specimen/hero.gif" width="100%" alt="The word Mekkdo changing weight and width, with Arabic under it"></a></p>

# Mekkdo

An Arabic and Latin headline typeface. One pen of even thickness draws both scripts, leaning to the right, with round ends and inner corners that look bitten. It grew out of the MEKK logo.

**[Try it at font.mekkdo.com](https://font.mekkdo.com)**, or open [the guide, 49 pages, PDF](documentation/Mekkdo.pdf). Free under the [Open Font License](OFL.txt).

It is made for large sizes. The two scripts share the pen, but each keeps its own balance: Latin horizontals are a little lighter than the verticals, Arabic baselines a little heavier.

## Nine weights, four widths, one file

![Nine weights, from 100 to 900, in English and Arabic](documentation/specimen/weights.png)

![Four widths: 50, 75, 100 and 150](documentation/specimen/widths.png)

| Axis | Tag | Range | Default |
|---|---|---|---|
| Weight | `wght` | 100 to 900 | 400 |
| Width | `wdth` | 50 to 150 | 100 |
| Optical size | `opsz` | 17 to 96 | 96 |

## What it does

<p>
<img src="documentation/specimen/kashida.gif" width="49%" alt="An Arabic word stretching as tatweel characters are typed">
<img src="documentation/specimen/liquid.gif" width="49%" alt="The word LIQUID with its letters melting into each other">
<img src="documentation/specimen/dots.gif" width="49%" alt="Arabic dots turning into a small D and O">
<img src="documentation/specimen/sets.gif" width="49%" alt="Other shapes for E, a, I, 4, 6 and zero">
</p>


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

## Letters

![Latin capitals and the Arabic alphabet](documentation/specimen/letters.png)

## Out there

Mockups made for the guide.

<p>
<img src="documentation/in-use/loud.jpg" width="49%" alt="The word LOUD over a stadium">
<img src="documentation/in-use/big.jpg" width="49%" alt="A large Arabic word on the side of a building">
<img src="documentation/in-use/late.jpg" width="49%" alt="The words LATE? RUN. along a metro train">
<img src="documentation/in-use/sail.jpg" width="49%" alt="An Arabic word on the sail of a boat">
</p>

## Posters

All set in Mekkdo.

![A wall of posters](documentation/posters/all.jpg)

<details>
<summary>20 of them, larger</summary>
<br>

<p><img src="documentation/posters/116.jpg" width="24%" alt="Mekkdo poster 116"> <img src="documentation/posters/104.jpg" width="24%" alt="Mekkdo poster 104"> <img src="documentation/posters/113.jpg" width="24%" alt="Mekkdo poster 113"> <img src="documentation/posters/84.jpg" width="24%" alt="Mekkdo poster 84"> <img src="documentation/posters/35.jpg" width="24%" alt="Mekkdo poster 35"> <img src="documentation/posters/71.jpg" width="24%" alt="Mekkdo poster 71"> <img src="documentation/posters/18.jpg" width="24%" alt="Mekkdo poster 18"> <img src="documentation/posters/81.jpg" width="24%" alt="Mekkdo poster 81"> <img src="documentation/posters/120.jpg" width="24%" alt="Mekkdo poster 120"> <img src="documentation/posters/96.jpg" width="24%" alt="Mekkdo poster 96"> <img src="documentation/posters/50.jpg" width="24%" alt="Mekkdo poster 50"> <img src="documentation/posters/56.jpg" width="24%" alt="Mekkdo poster 56"> <img src="documentation/posters/37.jpg" width="24%" alt="Mekkdo poster 37"> <img src="documentation/posters/64.jpg" width="24%" alt="Mekkdo poster 64"> <img src="documentation/posters/99.jpg" width="24%" alt="Mekkdo poster 99"> <img src="documentation/posters/82.jpg" width="24%" alt="Mekkdo poster 82"> <img src="documentation/posters/105.jpg" width="24%" alt="Mekkdo poster 105"> <img src="documentation/posters/55.jpg" width="24%" alt="Mekkdo poster 55"> <img src="documentation/posters/93.jpg" width="24%" alt="Mekkdo poster 93"> <img src="documentation/posters/78.jpg" width="24%" alt="Mekkdo poster 78"></p>

</details>

## On a website

```css
@font-face {
  font-family: "Mekkdo";
  src: url("Mekkdo[opsz,wdth,wght].woff2") format("woff2");
  font-weight: 100 900;
  font-stretch: 50% 150%;
}

h1 {
  font-family: "Mekkdo";
  font-weight: 900;
  font-stretch: 150%;
  font-feature-settings: "ss01"; /* Liquid */
}
```

The file is in [`fonts/webfonts`](fonts/webfonts). The desktop file is in [`fonts/variable`](fonts/variable).

## Building

The sources are UFO files (packed, `.ufoz`) with a designspace, in `sources/`.

    pip install -r requirements.txt
    gftools builder sources/config.yaml
    python sources/finish.py fonts/variable/*.ttf fonts/webfonts/*.woff2

`sources/drawing/` holds the scripts that draw the masters. They are only needed to redraw letters by rule; the UFO files can be edited directly in any font editor. To run them:

    cd sources/drawing
    python build.py && python motion.py mdo.pkl && python assemble.py

They need numpy, numba, shapely, fonttools and ufoLib2.

The Liquid bridges and a few letters were refined after that step, so the files in `sources/masters` and `sources/features.fea` are the ones to build from.

`FACE=DO OUT=some/folder python assemble.py` draws Mekkdo DO, the louder sister: every opening inside a letter is cut as a D or an O.

## Credits

Mekkdo is a project by Mohamed Mekawy and grows from his MEKK logo. No existing font was used as a source for the outlines.

## Changelog

**Version 1.015**

- Arabic, heavy weights: ح, ج and خ are open, and ح can no longer pass for ع.
- Arabic, heavy weights: the space inside ص, ض, ط and ظ is larger.
- These letters join the ones beside them without a step.

<details>
<summary>Earlier versions</summary>
<br>

**Version 1.014**

- The links written inside the font files now lead to mekkdo.com and font.mekkdo.com. The letters and the spacing are the same as in 1.013.

**Version 1.013**

- 64 new characters, 529 in all: Latin letters such as Ŋ, Ŧ, Ǧ, Ǿ and Ʒ, and Arabic letters such as ٻ, ٺ, ڜ, ڥ and ڨ.
- Thin weights: signs keep their distance from what is next to them, as in 10:30, C-3 and «E».
- Letters no longer lean into each other around a small sign, as in L’A, F.A and 7.4.

**Version 1.012**

- The 6 keeps its shape between Light and Black at small sizes.
- Arabic: the eye of the tah moves evenly from weight to weight.
- Smoother curves in the two-story a, &, §, ł and the capital ß of the small capitals.
- + = × ÷ − are now as wide as < and >, and the minus is a sign of its own.
- Liquid: six bridges end cleaner.

**Version 1.011**

- Arabic: the eye of the damma and the tanween stays open and round in heavy, wide styles.
- Two-story a (`ss05`): a smooth bowl in the heavy weights.
- Liquid: C and y stay joined in light, wide styles.
- Arabic: U+0658 is drawn without a dot.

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

</details>

## License

This Font Software is licensed under the SIL Open Font License, Version 1.1. This license is available with a FAQ at https://openfontlicense.org

The license covers the font. It does not grant any right to use the MEKK logo or brand, or the posters and photos in `documentation/`. See `documentation/image-license.txt`.
