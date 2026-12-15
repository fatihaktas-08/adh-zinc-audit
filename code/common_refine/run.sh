# Servalcat 0.4.142, CCP4 monomer library (github.com/MonomerLibrary/monomers)
export CLIBD_MON=/path/to/monomers
for adp in iso aniso; do for p in 41 39; do
servalcat refine_xtal_norefmac --hklin 8g$p.mtz --labin IOBS,SIGIOBS,R-free-flags --free 1 --model 8G$p.cif --monlib $CLIBD_MON -s xray --ncycle 10 --adp $adp -o r${p}_$adp
done; done
