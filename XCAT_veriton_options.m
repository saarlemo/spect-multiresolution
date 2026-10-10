function options = XCAT_veriton_options(varargin)
%XCAT_VERITON_OPTIONS Build the XCAT Veriton SPECT options.

setup_multiresolution_comparison();
options = mr_compare_veriton_options_for_case("XCAT", varargin{:});
end
