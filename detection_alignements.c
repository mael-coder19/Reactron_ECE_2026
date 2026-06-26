//
// Created by sofiane on 26/06/2026.
//
/* ============================================================================
 *  detection_alignements.c  -  Implementation de la detection / cascades
 * ==========================================================================*/
#include "detection_alignements.h"
#include "gestion_matrice.h"

/* ------------------------------------------------------------------------- */
int existeAlignement(char m[][NB_COLONNES])
{
    int l, c;

    /* Lignes : recherche d'une suite contigue >= LONGUEUR_MIN. */
    for (l = 0; l < NB_LIGNES; l++) {
        int debut = 0;
        while (debut < NB_COLONNES) {
            if (m[l][debut] == CELL_VIDE) { debut++; continue; }
            int fin = debut;
            while (fin < NB_COLONNES && m[l][fin] == m[l][debut]) fin++;
            if (fin - debut >= LONGUEUR_MIN) return 1;
            debut = fin;
        }
    }
    /* Colonnes : meme principe. */
    for (c = 0; c < NB_COLONNES; c++) {
        int debut = 0;
        while (debut < NB_LIGNES) {
            if (m[debut][c] == CELL_VIDE) { debut++; continue; }
            int fin = debut;
            while (fin < NB_LIGNES && m[fin][c] == m[debut][c]) fin++;
            if (fin - debut >= LONGUEUR_MIN) return 1;
            debut = fin;
        }
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
int detecterEtMarquer(char m[][NB_COLONNES], int marque[][NB_COLONNES])
{
    int l, c, total = 0;
    int reactionChaine[NB_TYPES];   /* 1 si le type declenche une reaction  */

    /* Reinitialisation des structures de travail. */
    for (l = 0; l < NB_LIGNES; l++)
        for (c = 0; c < NB_COLONNES; c++)
            marque[l][c] = 0;
    for (l = 0; l < NB_TYPES; l++)
        reactionChaine[l] = 0;

    /* --- Detection horizontale (alignements maximaux) --------------------- */
    for (l = 0; l < NB_LIGNES; l++) {
        int debut = 0;
        while (debut < NB_COLONNES) {
            if (m[l][debut] == CELL_VIDE) { debut++; continue; }
            int fin = debut;
            while (fin < NB_COLONNES && m[l][fin] == m[l][debut]) fin++;
            int longueur = fin - debut;
            if (longueur >= LONGUEUR_MIN) {
                int k;
                for (k = debut; k < fin; k++) marque[l][k] = 1;
                if (longueur >= SEUIL_REACTION_CHAINE) {
                    int idx = indiceType(m[l][debut]);
                    if (idx >= 0) reactionChaine[idx] = 1;
                }
            }
            debut = fin;
        }
    }

    /* --- Detection verticale --------------------------------------------- */
    for (c = 0; c < NB_COLONNES; c++) {
        int debut = 0;
        while (debut < NB_LIGNES) {
            if (m[debut][c] == CELL_VIDE) { debut++; continue; }
            int fin = debut;
            while (fin < NB_LIGNES && m[fin][c] == m[debut][c]) fin++;
            int longueur = fin - debut;
            if (longueur >= LONGUEUR_MIN) {
                int k;
                for (k = debut; k < fin; k++) marque[k][c] = 1;
                if (longueur >= SEUIL_REACTION_CHAINE) {
                    int idx = indiceType(m[debut][c]);
                    if (idx >= 0) reactionChaine[idx] = 1;
                }
            }
            debut = fin;
        }
    }

    /* --- Reactions en chaine : on marque TOUTES les cellules des types
     *     concernes, ou qu'elles soient (effet global cumulatif).          */
    for (l = 0; l < NB_LIGNES; l++)
        for (c = 0; c < NB_COLONNES; c++) {
            int idx = indiceType(m[l][c]);
            if (idx >= 0 && reactionChaine[idx])
                marque[l][c] = 1;
        }

    /* --- Comptage des cellules marquees. --------------------------------- */
    for (l = 0; l < NB_LIGNES; l++)
        for (c = 0; c < NB_COLONNES; c++)
            total += marque[l][c];

    return total;
}

/* ------------------------------------------------------------------------- */
void absorber(char m[][NB_COLONNES], int marque[][NB_COLONNES],
              int compteurs[NB_TYPES])
{
    int l, c;
    for (l = 0; l < NB_LIGNES; l++)
        for (c = 0; c < NB_COLONNES; c++) {
            if (marque[l][c]) {
                int idx = indiceType(m[l][c]);
                if (idx >= 0) compteurs[idx]++;
                m[l][c] = CELL_VIDE;
            }
        }
}

/* ------------------------------------------------------------------------- */
int permutationValide(char m[][NB_COLONNES], int l1, int c1, int l2, int c2)
{
    int valide;
    if (!sontAdjacentes(l1, c1, l2, c2)) return 0;

    echangerCellules(m, l1, c1, l2, c2);  /* 1) simulation de l'echange      */
    valide = existeAlignement(m);          /* 2) detection sur l'etat obtenu  */
    echangerCellules(m, l1, c1, l2, c2);  /* annulation : matrice inchangee  */
    return valide;
}

/* ------------------------------------------------------------------------- */
int existeCoupPossible(char m[][NB_COLONNES])
{
    int l, c;
    for (l = 0; l < NB_LIGNES; l++)
        for (c = 0; c < NB_COLONNES; c++) {
            if (c + 1 < NB_COLONNES && permutationValide(m, l, c, l, c + 1))
                return 1;
            if (l + 1 < NB_LIGNES && permutationValide(m, l, c, l + 1, c))
                return 1;
        }
    return 0;
}

/* ------------------------------------------------------------------------- */
int stabiliser(char m[][NB_COLONNES], int compteurs[NB_TYPES],
               FonctionRendu rendu, void *contexte)
{
    int marque[NB_LIGNES][NB_COLONNES];
    int cycles = 0;

    /* Tant qu'un alignement supprimable subsiste, on enchaine un cycle :
     *   detection -> suppression -> gravite -> remplissage.                */
    while (detecterEtMarquer(m, marque) > 0) {
        absorber(m, marque, compteurs);
        if (rendu) rendu(contexte);     /* affichage de l'etat "troue"       */

        appliquerGravite(m);
        if (rendu) rendu(contexte);     /* affichage apres gravite+remplissage*/

        cycles++;
    }
    return cycles;
}