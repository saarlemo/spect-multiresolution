function options = NEMA_veriton_options(varargin)
%NEMA_VERITON_OPTIONS Build the NEMA Veriton SPECT options.

setup_multiresolution_comparison();
options = mr_compare_veriton_options_for_case("NEMA", varargin{:});
end
