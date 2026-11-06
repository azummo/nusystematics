SET(NUSYST_LIBS
  nusystematics_GENIEReWeight_config
  nusystematics_systproviders_BeRPAWeight_tool
  nusystematics_systproviders_EbLepMomShift_tool
  nusystematics_systproviders_FSILikeEAvailSmearing_tool
  nusystematics_systproviders_GENIEReWeight_tool
  nusystematics_systproviders_MINERvAE2p2h_tool
  nusystematics_systproviders_MINERvAq0q3Weighting_tool
  nusystematics_systproviders_MiscInteractionSysts_tool
  nusystematics_systproviders_MKSinglePiTemplate_tool
  nusystematics_systproviders_NOvAStyleNonResPionNorm_tool
)

SET(SYSTTOOLS_LIBS
  systematicstools_utility
  systematicstools_interpreters
  systematicstools_interface)

SET(SYSTTOOLS_APPS
  GenerateSystProviderConfigNuSyst
  ReWeightGHep
  makeCAF)

foreach(APPNAME ${SYSTTOOLS_APPS})
  cet_make_exec(${APPNAME}
  SOURCE ${APPNAME}.cc
  LIBRARIES
    ${SYSTTOOLS_LIBS}
    ${NUSYST_LIBS}
    ${GENIE_LIB_LIST}
    ${LOG4CPP}
    ${XML2}
    ${FHICLCPP}
    art_Utilities
    cetlib
    cetlib_except
  )
endforeach()

