use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExampleLigand {
    pub id: &'static str,
    pub name: &'static str,
    pub subtitle: &'static str,
    pub formula: &'static str,
    pub highlights: &'static str,
    pub format: &'static str,
    pub content: &'static str,
}

pub fn builtin_examples() -> Vec<ExampleLigand> {
    vec![
        ExampleLigand {
            id: "ethyl_chlorobenzoate",
            name: "Ethyl 4-Chlorobenzoate",
            subtitle: "Aromatic ester with para-chloro halogen σ-hole",
            formula: "C9H9ClO2",
            highlights: "6-ring phenyl + ethyl ester + Ar-Cl σ-hole LPH (1.64 Å) + multi-term Fourier dihedral",
            format: "mol2",
            content: ETHYL_CHLOROBENZOATE_MOL2,
        },
        ExampleLigand {
            id: "aspirin",
            name: "Aspirin",
            subtitle: "Acetylsalicylic acid (ortho-ester + carboxylic acid)",
            formula: "C9H8O4",
            highlights: "Aromatic ester + carboxylic acid + planar sp2 impropers + Urey-Bradley angles",
            format: "mol2",
            content: ASPIRIN_MOL2,
        },
        ExampleLigand {
            id: "caffeine",
            name: "Caffeine",
            subtitle: "1,3,7-Trimethylxanthine (fused 5/6 purine dione)",
            formula: "C8H10N4O2",
            highlights: "Fused 5/6 aromatic heterocycle + bridgehead CG2RC0 + ring amide carbonyls",
            format: "mol2",
            content: CAFFEINE_MOL2,
        },
        ExampleLigand {
            id: "ibuprofen",
            name: "Ibuprofen",
            subtitle: "(S)-2-(4-Isobutylphenyl)propanoic acid",
            formula: "C13H18O2",
            highlights: "Para-disubstituted phenyl + chiral methine CG311 + aliphatic isobutyl + acid",
            format: "mol2",
            content: IBUPROFEN_MOL2,
        },
        ExampleLigand {
            id: "chlorobenzene",
            name: "Chlorobenzene",
            subtitle: "Reference aromatic halogen σ-hole benchmark",
            formula: "C6H5Cl",
            highlights: "Exact RTF BCI benchmark + collinear CLGR1 σ-hole LP1 at 1.64 Å",
            format: "mol2",
            content: CHLOROBENZENE_MOL2,
        },
    ]
}

/// Public textbook molecule: Ethyl 4-chlorobenzoate (C9H9ClO2)
/// Demonstrates Stage 1 name deduplication, Stage 3 Kekulization, Stage 4 CLGR1 -> LP1 (1.64 Å),
/// Stage 5 BCI partial charges, and Stage 6 multi-term Fourier ester torsion (n=1,2,6).
pub const ETHYL_CHLOROBENZOATE_MOL2: &str = r#"@<TRIPOS>MOLECULE
ECLB
 21 21 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C          -2.8000    0.0000    0.0000 C.ar      1 ECLB  0.0000
      2 C          -2.1000    1.2124    0.0200 C.ar      1 ECLB  0.0000
      3 C          -0.7000    1.2124    0.0200 C.ar      1 ECLB  0.0000
      4 C           0.0000    0.0000    0.0000 C.ar      1 ECLB  0.0000
      5 C          -0.7000   -1.2124   -0.0200 C.ar      1 ECLB  0.0000
      6 C          -2.1000   -1.2124   -0.0200 C.ar      1 ECLB  0.0000
      7 CL         -4.5350    0.0000    0.0000 Cl        1 ECLB  0.0000
      8 C           1.4900    0.0000    0.0000 C.2       1 ECLB  0.0000
      9 O           2.1200    1.0450    0.0400 O.2       1 ECLB  0.0000
     10 O           2.1100   -1.1850   -0.0400 O.3       1 ECLB  0.0000
     11 C           3.5400   -1.2500   -0.0500 C.3       1 ECLB  0.0000
     12 C           4.0600   -2.6800   -0.0900 C.3       1 ECLB  0.0000
     13 H          -2.6400    2.1480    0.0400 H         1 ECLB  0.0000
     14 H          -0.1600    2.1480    0.0400 H         1 ECLB  0.0000
     15 H          -0.1600   -2.1480   -0.0400 H         1 ECLB  0.0000
     16 H          -2.6400   -2.1480   -0.0400 H         1 ECLB  0.0000
     17 H           3.9200   -0.7200    0.8200 H         1 ECLB  0.0000
     18 H           3.9000   -0.7400   -0.9400 H         1 ECLB  0.0000
     19 H           5.1500   -2.6900   -0.1000 H         1 ECLB  0.0000
     20 H           3.7000   -3.2000    0.8000 H         1 ECLB  0.0000
     21 H           3.6800   -3.2200   -0.9600 H         1 ECLB  0.0000
@<TRIPOS>BOND
     1     1     2 ar
     2     2     3 ar
     3     3     4 ar
     4     4     5 ar
     5     5     6 ar
     6     6     1 ar
     7     1     7 1
     8     4     8 1
     9     8     9 2
    10     8    10 1
    11    10    11 1
    12    11    12 1
    13     2    13 1
    14     3    14 1
    15     5    15 1
    16     6    16 1
    17    11    17 1
    18    11    18 1
    19    12    19 1
    20    12    20 1
    21    12    21 1
"#;

pub const ASPIRIN_MOL2: &str = r#"@<TRIPOS>MOLECULE
ASPIRIN
 21 21 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C          -1.4000    0.0000    0.0000 C.ar      1 ASP  0.0000
      2 C          -0.7000    1.2124    0.0000 C.ar      1 ASP  0.0000
      3 C           0.7000    1.2124    0.0000 C.ar      1 ASP  0.0000
      4 C           1.4000    0.0000    0.0000 C.ar      1 ASP  0.0000
      5 C           0.7000   -1.2124    0.0000 C.ar      1 ASP  0.0000
      6 C          -0.7000   -1.2124    0.0000 C.ar      1 ASP  0.0000
      7 C           1.4500    2.5000    0.0200 C.2       1 ASP  0.0000
      8 O           2.6700    2.5500    0.0600 O.2       1 ASP  0.0000
      9 O           0.6800    3.6100   -0.0100 O.3       1 ASP  0.0000
     10 O           2.7800    0.0000   -0.0400 O.3       1 ASP  0.0000
     11 C           3.5200   -1.1200    0.2000 C.2       1 ASP  0.0000
     12 O           3.0400   -2.1800    0.5500 O.2       1 ASP  0.0000
     13 C           4.9900   -0.9100   -0.0200 C.3       1 ASP  0.0000
     14 H          -2.4800    0.0000    0.0000 H         1 ASP  0.0000
     15 H          -1.2400    2.1480    0.0000 H         1 ASP  0.0000
     16 H           1.2400   -2.1480    0.0000 H         1 ASP  0.0000
     17 H          -1.2400   -2.1480    0.0000 H         1 ASP  0.0000
     18 H           1.2400    4.3900    0.0100 H         1 ASP  0.0000
     19 H           5.5300   -1.8400    0.1600 H         1 ASP  0.0000
     20 H           5.1800   -0.5700   -1.0400 H         1 ASP  0.0000
     21 H           5.3600   -0.1500    0.6700 H         1 ASP  0.0000
@<TRIPOS>BOND
     1     1     2 ar
     2     2     3 ar
     3     3     4 ar
     4     4     5 ar
     5     5     6 ar
     6     6     1 ar
     7     3     7 1
     8     7     8 2
     9     7     9 1
    10     4    10 1
    11    10    11 1
    12    11    12 2
    13    11    13 1
    14     1    14 1
    15     2    15 1
    16     5    16 1
    17     6    17 1
    18     9    18 1
    19    13    19 1
    20    13    20 1
    21    13    21 1
"#;

pub const CAFFEINE_MOL2: &str = r#"@<TRIPOS>MOLECULE
CAFF
 24 25 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 N          -1.2800    1.1500    0.0000 N.pl3     1 CAFF 0.0000
      2 C          -2.1200    0.0400    0.0000 C.2       1 CAFF 0.0000
      3 O          -3.3400    0.1200    0.0000 O.2       1 CAFF 0.0000
      4 N          -1.4500   -1.1800    0.0000 N.pl3     1 CAFF 0.0000
      5 C          -0.0800   -1.1900    0.0000 C.ar      1 CAFF 0.0000
      6 C           0.6200    0.0100    0.0000 C.ar      1 CAFF 0.0000
      7 C           0.0800    1.3300    0.0000 C.2       1 CAFF 0.0000
      8 O           0.7600    2.3500    0.0000 O.2       1 CAFF 0.0000
      9 N           1.9700   -0.2500    0.0000 N.pl3     1 CAFF 0.0000
     10 C           2.0700   -1.6000    0.0000 C.ar      1 CAFF 0.0000
     11 N           0.8700   -2.2000    0.0000 N.ar      1 CAFF 0.0000
     12 C          -1.9100    2.4700    0.0000 C.3       1 CAFF 0.0000
     13 C          -2.2400   -2.4100    0.0000 C.3       1 CAFF 0.0000
     14 C           3.0800    0.6800    0.0000 C.3       1 CAFF 0.0000
     15 H           3.0200   -2.1200    0.0000 H         1 CAFF 0.0000
     16 H          -2.9900    2.3700    0.0000 H         1 CAFF 0.0000
     17 H          -1.6000    3.0100    0.8900 H         1 CAFF 0.0000
     18 H          -1.6000    3.0100   -0.8900 H         1 CAFF 0.0000
     19 H          -3.3000   -2.1600    0.0000 H         1 CAFF 0.0000
     20 H          -2.0000   -2.9900    0.8900 H         1 CAFF 0.0000
     21 H          -2.0000   -2.9900   -0.8900 H         1 CAFF 0.0000
     22 H           4.0100    0.1200    0.0000 H         1 CAFF 0.0000
     23 H           3.0300    1.3100    0.8900 H         1 CAFF 0.0000
     24 H           3.0300    1.3100   -0.8900 H         1 CAFF 0.0000
@<TRIPOS>BOND
     1     1     2 1
     2     2     3 2
     3     2     4 1
     4     4     5 1
     5     5     6 ar
     6     6     7 1
     7     7     8 2
     8     7     1 1
     9     6     9 ar
    10     9    10 ar
    11    10    11 ar
    12    11     5 ar
    13     1    12 1
    14     4    13 1
    15     9    14 1
    16    10    15 1
    17    12    16 1
    18    12    17 1
    19    12    18 1
    20    13    19 1
    21    13    20 1
    22    13    21 1
    23    14    22 1
    24    14    23 1
    25    14    24 1
"#;

pub const IBUPROFEN_MOL2: &str = r#"@<TRIPOS>MOLECULE
IBUP
 33 33 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C          -1.4000    0.0000    0.0000 C.ar      1 IBUP 0.0000
      2 C          -0.7000    1.2124    0.0000 C.ar      1 IBUP 0.0000
      3 C           0.7000    1.2124    0.0000 C.ar      1 IBUP 0.0000
      4 C           1.4000    0.0000    0.0000 C.ar      1 IBUP 0.0000
      5 C           0.7000   -1.2124    0.0000 C.ar      1 IBUP 0.0000
      6 C          -0.7000   -1.2124    0.0000 C.ar      1 IBUP 0.0000
      7 C          -2.9000    0.0000    0.0500 C.3       1 IBUP 0.0000
      8 C          -3.5500    1.3600    0.2600 C.3       1 IBUP 0.0000
      9 C          -5.0600    1.2500    0.4000 C.3       1 IBUP 0.0000
     10 C          -3.1600    2.2800   -0.8900 C.3       1 IBUP 0.0000
     11 C           2.9100    0.0000    0.0400 C.3       1 IBUP 0.0000
     12 C           3.5200   -1.3600    0.3400 C.3       1 IBUP 0.0000
     13 C           3.4800    0.5800   -1.2300 C.2       1 IBUP 0.0000
     14 O           2.8500    0.6600   -2.2700 O.2       1 IBUP 0.0000
     15 O           4.7700    1.0100   -1.1400 O.3       1 IBUP 0.0000
     16 H          -1.2400    2.1480    0.0000 H         1 IBUP 0.0000
     17 H           1.2400    2.1480    0.0000 H         1 IBUP 0.0000
     18 H           1.2400   -2.1480    0.0000 H         1 IBUP 0.0000
     19 H          -1.2400   -2.1480    0.0000 H         1 IBUP 0.0000
     20 H          -3.2500   -0.6600    0.8500 H         1 IBUP 0.0000
     21 H          -3.2500   -0.4400   -0.8900 H         1 IBUP 0.0000
     22 H          -3.1800    1.8100    1.1900 H         1 IBUP 0.0000
     23 H          -5.5200    2.2300    0.5400 H         1 IBUP 0.0000
     24 H          -5.3200    0.6300    1.2600 H         1 IBUP 0.0000
     25 H          -5.4700    0.7900   -0.5000 H         1 IBUP 0.0000
     26 H          -3.6100    3.2700   -0.7700 H         1 IBUP 0.0000
     27 H          -3.5100    1.8600   -1.8400 H         1 IBUP 0.0000
     28 H          -2.0800    2.4000   -0.9400 H         1 IBUP 0.0000
     29 H           3.2400    0.6600    0.8500 H         1 IBUP 0.0000
     30 H           4.6100   -1.3000    0.3700 H         1 IBUP 0.0000
     31 H           3.2100   -2.0800   -0.4200 H         1 IBUP 0.0000
     32 H           3.1700   -1.7300    1.3100 H         1 IBUP 0.0000
     33 H           5.0900    1.3600   -1.9800 H         1 IBUP 0.0000
@<TRIPOS>BOND
     1     1     2 ar
     2     2     3 ar
     3     3     4 ar
     4     4     5 ar
     5     5     6 ar
     6     6     1 ar
     7     1     7 1
     8     7     8 1
     9     8     9 1
    10     8    10 1
    11     4    11 1
    12    11    12 1
    13    11    13 1
    14    13    14 2
    15    13    15 1
    16     2    16 1
    17     3    17 1
    18     5    18 1
    19     6    19 1
    20     7    20 1
    21     7    21 1
    22     8    22 1
    23     9    23 1
    24     9    24 1
    25     9    25 1
    26    10    26 1
    27    10    27 1
    28    10    28 1
    29    11    29 1
    30    12    30 1
    31    12    31 1
    32    12    32 1
    33    15    33 1
"#;

pub const CHLOROBENZENE_MOL2: &str = r#"@<TRIPOS>MOLECULE
CHLB
 12 12 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C          -1.4000    0.0000    0.0000 C.ar      1 CHLB 0.0000
      2 C          -0.7000    1.2124    0.0000 C.ar      1 CHLB 0.0000
      3 C           0.7000    1.2124    0.0000 C.ar      1 CHLB 0.0000
      4 C           1.4000    0.0000    0.0000 C.ar      1 CHLB 0.0000
      5 C           0.7000   -1.2124    0.0000 C.ar      1 CHLB 0.0000
      6 C          -0.7000   -1.2124    0.0000 C.ar      1 CHLB 0.0000
      7 CL         -3.1350    0.0000    0.0000 Cl        1 CHLB 0.0000
      8 H          -1.2400    2.1480    0.0000 H         1 CHLB 0.0000
      9 H           1.2400    2.1480    0.0000 H         1 CHLB 0.0000
     10 H           2.4800    0.0000    0.0000 H         1 CHLB 0.0000
     11 H           1.2400   -2.1480    0.0000 H         1 CHLB 0.0000
     12 H          -1.2400   -2.1480    0.0000 H         1 CHLB 0.0000
@<TRIPOS>BOND
     1     1     2 ar
     2     2     3 ar
     3     3     4 ar
     4     4     5 ar
     5     5     6 ar
     6     6     1 ar
     7     1     7 1
     8     2     8 1
     9     3     9 1
    10     4    10 1
    11     5    11 1
    12     6    12 1
"#;
