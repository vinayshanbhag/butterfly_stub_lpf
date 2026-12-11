<Qucs Schematic 0.0.19>
<Properties>
  <View=-604,-394,1552,956,0.929533,330,67>
  <Grid=10,10,1>
  <DataSet=butterfly_lpf.dat>
  <DataDisplay=butterfly_lpf.dpl>
  <OpenDisplay=1>
  <Script=butterfly_lpf.m>
  <RunScript=0>
  <showFrame=0>
  <FrameText0=Title>
  <FrameText1=Drawn By:>
  <FrameText2=Date:>
  <FrameText3=Revision:>
</Properties>
<Symbol>
</Symbol>
<Components>
  <GND * 1 90 480 0 0 0 0>
  <Pac P1 1 90 400 18 -26 0 1 "1" 1 "50 Ohm" 1 "0 dBm" 0 "1 GHz" 0 "26.85" 0>
  <Pac P2 1 1050 390 18 -26 0 1 "2" 1 "50 Ohm" 1 "0 dBm" 0 "1 GHz" 0 "26.85" 0>
  <GND * 1 1050 480 0 0 0 0>
  <GND * 1 90 20 0 0 0 0>
  <Pac P3 1 90 -60 18 -26 0 1 "3" 1 "50 Ohm" 1 "0 dBm" 0 "1 GHz" 0 "26.85" 0>
  <Pac P4 1 1050 -70 18 -26 0 1 "4" 1 "50 Ohm" 1 "0 dBm" 0 "1 GHz" 0 "26.85" 0>
  <GND * 1 1050 20 0 0 0 0>
  <SUBST JLC_7628_L1_L2_no_mask 1 610 620 -30 24 0 0 "4.4" 1 "0.2104mm" 1 "35um" 1 "0.018" 1 "1.72e-8" 1 "1.8um" 1>
  <SUBST JLC_7628_L1_L2_with_mask 1 610 830 -30 24 0 0 "4.55" 1 "0.2104mm" 1 "35um" 1 "0.021" 1 "1.72e-8" 1 "1.8um" 1>
  <Eqn Eqn2 1 840 40 -28 15 0 0 "S21_dB_with_solder_mask=dB(S[4,3])" 1 "S11_dB_with_solder_mask=dB(S[3,3])" 1 "yes" 0>
  <Eqn Eqn1 1 760 680 -28 15 0 0 "S21_dB_no_solder_mask=dB(S[2,1])" 1 "S11_dB_no_solder_mask=dB(S[1,1])" 1 "yes" 0>
  <MLIN MS1 1 230 300 -25 15 0 0 "JLC_7628_L1_L2_no_mask" 1 "feeder_w_no_mask" 1 "5 mm" 1 "Hammerstad" 0 "Kirschning" 0 "26.85" 0>
  <MLIN MS2 1 980 300 -103 -72 0 0 "JLC_7628_L1_L2_no_mask" 1 "feeder_w_no_mask" 1 "5 mm" 1 "Hammerstad" 0 "Kirschning" 0 "26.85" 0>
  <MLIN MS5 1 630 300 -82 -62 0 2 "JLC_7628_L1_L2_no_mask" 1 "ind_w_no_mask" 1 "ind_len_no_mask" 1 "Hammerstad" 0 "Kirschning" 0 "26.85" 0>
  <MRSTUB MS6 1 520 190 -96 -94 0 0 "JLC_7628_L1_L2_no_mask" 1 "r_i_no_mask" 1 "r_o_no_mask" 1 "ang_no_mask" 1>
  <MRSTUB MS7 1 760 190 -54 -93 0 0 "JLC_7628_L1_L2_no_mask" 1 "r_i_no_mask" 1 "r_o_no_mask" 1 "ang_no_mask" 1>
  <MRSTUB MS8 1 520 420 -86 31 0 2 "JLC_7628_L1_L2_no_mask" 1 "r_i_no_mask" 1 "r_o_no_mask" 1 "ang_no_mask" 1>
  <MRSTUB MS9 1 760 420 -83 31 0 2 "JLC_7628_L1_L2_no_mask" 1 "r_i_no_mask" 1 "r_o_no_mask" 1 "ang_no_mask" 1>
  <MLIN MS12 1 230 -160 -26 15 0 0 "JLC_7628_L1_L2_with_mask" 1 "feeder_w_with_mask" 1 "5 mm" 1 "Hammerstad" 0 "Kirschning" 0 "26.85" 0>
  <MLIN MS11 1 980 -160 -103 -76 0 0 "JLC_7628_L1_L2_with_mask" 1 "feeder_w_with_mask" 1 "5 mm" 1 "Hammerstad" 0 "Kirschning" 0 "26.85" 0>
  <MLIN MS10 1 630 -160 -84 -66 0 2 "JLC_7628_L1_L2_with_mask" 1 "ind_w_with_mask" 1 "ind_len_with_mask" 1 "Hammerstad" 0 "Kirschning" 0 "26.85" 0>
  <MRSTUB MS13 1 520 -270 -56 -104 0 0 "JLC_7628_L1_L2_with_mask" 1 "r_i_with_mask" 1 "r_o_with_mask" 1 "ang_with_mask" 1>
  <MRSTUB MS14 1 760 -270 -58 -99 0 0 "JLC_7628_L1_L2_with_mask" 1 "r_i_with_mask" 1 "r_o_with_mask" 1 "ang_with_mask" 1>
  <MRSTUB MS15 1 520 -40 -63 35 0 2 "JLC_7628_L1_L2_with_mask" 1 "r_i_with_mask" 1 "r_o_with_mask" 1 "ang_with_mask" 1>
  <MRSTUB MS16 1 760 -40 31 -33 0 2 "JLC_7628_L1_L2_with_mask" 1 "r_i_with_mask" 1 "r_o_with_mask" 1 "ang_with_mask" 1>
  <.SP SP1 1 380 580 0 67 0 0 "log" 1 "1MHz" 1 "6000MHz" 1 "378" 1 "no" 0 "1" 0 "2" 0 "no" 0 "no" 0>
  <Eqn NO_SOLDERMASK 1 1190 340 -24 11 0 0 "feeder_w_no_mask=0.373e-3" 1 "ind_w_no_mask=0.15e-3" 1 "ind_len_no_mask=11.435e-3" 1 "r_i_no_mask=0.186e-3" 1 "r_o_no_mask=2.367e-3" 1 "ang_no_mask=75" 1 "yes" 0>
  <Eqn WITH_SOLDERMASK 1 1200 -70 -24 11 0 0 "feeder_w_with_mask=0.355e-3" 1 "ind_w_with_mask=0.15e-3" 1 "ind_len_with_mask=11.574e-3" 1 "r_i_with_mask=0.178e-3" 1 "r_o_with_mask=2.324e-3" 1 "ang_with_mask=75" 1 "yes" 0>
</Components>
<Wires>
  <90 430 90 480 "" 0 0 0 "">
  <1050 420 1050 480 "" 0 0 0 "">
  <660 300 760 300 "" 0 0 0 "">
  <520 300 600 300 "" 0 0 0 "">
  <1050 300 1050 360 "" 0 0 0 "">
  <1010 300 1050 300 "" 0 0 0 "">
  <760 200 760 300 "" 0 0 0 "">
  <520 200 520 300 "" 0 0 0 "">
  <760 300 950 300 "" 0 0 0 "">
  <260 300 520 300 "" 0 0 0 "">
  <90 300 90 370 "" 0 0 0 "">
  <90 300 200 300 "" 0 0 0 "">
  <520 300 520 410 "" 0 0 0 "">
  <760 300 760 410 "" 0 0 0 "">
  <90 -30 90 20 "" 0 0 0 "">
  <1050 -40 1050 20 "" 0 0 0 "">
  <660 -160 760 -160 "" 0 0 0 "">
  <520 -160 600 -160 "" 0 0 0 "">
  <1050 -160 1050 -100 "" 0 0 0 "">
  <1010 -160 1050 -160 "" 0 0 0 "">
  <760 -260 760 -160 "" 0 0 0 "">
  <520 -260 520 -160 "" 0 0 0 "">
  <760 -160 950 -160 "" 0 0 0 "">
  <260 -160 520 -160 "" 0 0 0 "">
  <90 -160 90 -90 "" 0 0 0 "">
  <90 -160 200 -160 "" 0 0 0 "">
  <520 -160 520 -50 "" 0 0 0 "">
  <760 -160 760 -50 "" 0 0 0 "">
</Wires>
<Diagrams>
</Diagrams>
<Paintings>
</Paintings>
