# darklight-timing-work
A couple scripts from work on GEMini for the DarkLight experiment (fall 2025).

make_lookup: used to make a lookup table of pulse shapes (in the digitization step of GEMini, pulse shapes are randomly sampled from this table to create time-dependent signals).

multi_adc_each_apv: used to plot the ADC vs. sample number of the peak channel for each APV. Also plots the subleading channels (on either side of the peak), and sub-subleading channels (on either side of the subleading channels). 

To run the code: run ```g++ make_lookup.cpp -o make_lookup $(root-config --cflags --libs)``` then ```./make_lookup```
