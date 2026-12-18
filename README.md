# Vibrations des structures : codes MATLAB du livre

Programmes du livre *Vibrations des structures, du débutant à l'expert*
(Dr. Mohamed JANANE ALLAH) : un script par chapitre et une bibliothèque commune.

## Utilisation

```matlab
lancer(1:21)   % exécute tous les chapitres
chap20         % un seul script
```

- `chap01.m` à `chap21.m` : un script par chapitre (`chap20b.m`, durée de simulation, est lancé avec le chapitre 20).
- `lib/` : matériaux FGM poreux, éléments finis de plaque (Mindlin, TSDT), Newmark,
  méthode asymptotique numérique (MAN), équilibrage harmonique.
- `abaqus/` : écriture et lancement des calculs de comparaison (chapitre 20).
- `sorties/` : sorties de référence.

Les figures sont écrites dans `figures/`.

## Prérequis

- MATLAB R2021a (version utilisée pour les résultats du livre).
- Abaqus, facultatif, pour le chapitre 20 (résultats obtenus avec la version 6.14,
  lancée par `C:\SIMULIA\Abaqus\Commands\abaqus.bat` ; adapter ce chemin dans
  `chap20.m` et `abaqus/abq_lancer.m`). Sans Abaqus, le script fait le reste.
  Les calculs Abaqus en intégration temporelle durent environ 20 minutes chacun.

## Résonance d'une plaque (chapitre 20)

Courbe de réponse non linéaire d'une plaque FGM poreuse : théorie de Reddy (TSDT),
équilibrage harmonique et continuation par la MAN.

```matlab
addpath lib
m = struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1,'p',0.1,'s',1);
P = tsdt_vk(1, 0.05, 8, m, 0.02);          % côté, épaisseur, maillage, matériau, amortissement
B = mhb_modele(P, 3);                      % 3 harmoniques
R = mhb_man(P, B, 6e5, 0.6*P.om(1), 1.7*P.om(1));
plot(R.w/P.om(1), R.A/P.h)
```

## Licence

MIT (voir `LICENSE`). Programmes pédagogiques : ils ne remplacent pas un code validé
pour le dimensionnement.
