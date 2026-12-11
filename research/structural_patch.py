import pathlib
p=pathlib.Path("src/tb_model.cpp")
s=p.read_text()
# Preserve C++ API and the exact legacy path for a length-11 vector.
a="  int           nRes = setup_pars[1];"
assert s.count(a)==1
s=s.replace(a,a+"""
  // Research extension: optional flattened month-major age-specific rate arrays.
  // A legacy 11-element input keeps the original indexing and arithmetic.
  const bool time_usb = net_mig_usb.size() != 11;
  const bool time_nusb = net_mig_nusb.size() != 11;
  if ((time_usb && net_mig_usb.size() < static_cast<size_t>(nYrs * 12 * 11)) ||
      (time_nusb && net_mig_nusb.size() < static_cast<size_t>(nYrs * 12 * 11)))
    Rcpp::stop("Incomplete monthly migration arrays");
""")
assert s.count("net_mig_usb[ag]")==1 and s.count("net_mig_nusb[ag]")==2
s=s.replace("net_mig_usb[ag]","net_mig_usb[time_usb ? s*11+ag : ag]").replace("net_mig_nusb[ag]","net_mig_nusb[time_nusb ? s*11+ag : ag]")
p.write_text(s)
p=pathlib.Path("R/param_initial.R")
s=p.read_text()
a="  return(InputParams)"
assert s.count(a)==1
s=s.replace(a,"""  research_hook <- getOption("mitus.research.input_hook", NULL)
  if (!is.null(research_hook)) {
    stopifnot(is.function(research_hook))
    InputParams <- research_hook(InputParams, PV, loc)
  }
"""+a)
p.write_text(s)
