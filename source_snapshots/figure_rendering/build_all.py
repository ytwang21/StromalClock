"""Rebuild the current five-figure delivery, using saved scientific results."""
import harmonize_figures as h
import render_fig3_balanced as f3
import render_main_fig4_fig5 as f4
import render_fig5_response_main as f5
if __name__=='__main__':
    h.external_subtypes()
    h.fig1()
    h.fig2()
    f3.main()
    findings=f4.fig4();f4.documentation(findings,{})
    h.external_response()
    f5.main()
    from validate_palette_delivery import main as validate
    validate()
