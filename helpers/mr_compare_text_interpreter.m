function interpreter = mr_compare_text_interpreter(cfg)
%MR_COMPARE_TEXT_INTERPRETER Return configured MATLAB text interpreter.

if isfield(cfg, "useLatexInterpreter") && logical(cfg.useLatexInterpreter)
    interpreter = "latex";
else
    interpreter = "none";
end
end
