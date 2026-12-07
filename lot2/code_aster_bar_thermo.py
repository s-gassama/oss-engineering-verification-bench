# code_aster : barre thermo-elastique bridee axialement, chauffee de dT, libre en y.
# Reference : uy(y = h) = (1 + nu) alpha dT h ; sigma_xx = -E alpha dT.
import os
from code_aster.Commands import *

DEBUT()

E, NU, ALPHA, T0, T1, H = 200e9, 0.3, 12e-6, 20.0, 120.0, 0.1

MA = LIRE_MAILLAGE(UNITE=20, FORMAT="GMSH")
MA = DEFI_GROUP(reuse=MA, MAILLAGE=MA, CREA_GROUP_NO=(_F(GROUP_MA="TOP"), _F(GROUP_MA="BAR")))
MO = AFFE_MODELE(MAILLAGE=MA, AFFE=_F(GROUP_MA="BAR", PHENOMENE="MECANIQUE", MODELISATION="C_PLAN"))
MAT = DEFI_MATERIAU(ELAS=_F(E=E, NU=NU, ALPHA=ALPHA))
TEMP = CREA_CHAMP(TYPE_CHAM="NOEU_TEMP_R", OPERATION="AFFE", MAILLAGE=MA,
                  AFFE=_F(TOUT="OUI", NOM_CMP="TEMP", VALE=T1))
CHMAT = AFFE_MATERIAU(MAILLAGE=MA, AFFE=_F(TOUT="OUI", MATER=MAT),
                      AFFE_VARC=_F(TOUT="OUI", NOM_VARC="TEMP", CHAM_GD=TEMP, VALE_REF=T0))
BC = AFFE_CHAR_MECA(MODELE=MO, DDL_IMPO=(_F(GROUP_MA=("LEFT", "RIGHT"), DX=0.0),
                                         _F(GROUP_MA="P0", DY=0.0)))
RESU = MECA_STATIQUE(MODELE=MO, CHAM_MATER=CHMAT, EXCIT=_F(CHARGE=BC))
RESU = CALC_CHAMP(reuse=RESU, RESULTAT=RESU, CONTRAINTE=("SIGM_NOEU",))

TAB = POST_RELEVE_T(ACTION=_F(OPERATION="EXTRACTION", INTITULE="UY", RESULTAT=RESU,
                              NOM_CHAM="DEPL", GROUP_NO="TOP", NOM_CMP="DY"))
TABS = POST_RELEVE_T(ACTION=_F(OPERATION="EXTRACTION", INTITULE="SXX", RESULTAT=RESU,
                               NOM_CHAM="SIGM_NOEU", GROUP_NO="BAR", NOM_CMP="SIXX"))
uy = TAB.EXTR_TABLE().values()["DY"]
sxx = TABS.EXTR_TABLE().values()["SIXX"]
dT = T1 - T0
with open(os.environ["BANC_OUT"], "w") as f:
    f.write("uy_top_mean %.12e ref %.12e\n" % (sum(uy) / len(uy), (1 + NU) * ALPHA * dT * H))
    f.write("uy_top_min %.12e uy_top_max %.12e\n" % (min(uy), max(uy)))
    f.write("sxx_mean %.12e ref %.12e\n" % (sum(sxx) / len(sxx), -E * ALPHA * dT))
FIN()
