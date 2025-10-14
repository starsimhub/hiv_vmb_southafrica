import pandas as pd
import plotly.graph_objects as go


def plot_cst_sankey(
    pregnancy_df,
    output_file="figures/pregnancy_cst_sankey.html",
    title="CST Transitions Across Gestational Months",
    save_png=True,
):
    """
    Create a Sankey diagram from pregnancy_df showing CST transitions across gestational months,
    with consistent colors and node order (CST1, CST3, CST4) for each month.

    Args:
        pregnancy_df: DataFrame with CST data across time periods
        output_file: Path to save the HTML output
        title: Title for the diagram
        save_png: If True, also save a PNG version of the diagram
    """

    # Define CSTs and colors
    cst_order = [1, 3, 4]
    cst_colors = {
        1: "rgba(44, 160, 44, 0.8)",  # Green
        3: "rgba(31, 119, 180, 0.8)",  # Blue
        4: "rgba(214, 39, 40, 0.8)",  # Red
    }

    months = list(pregnancy_df.columns)
    n_months = len(months)

    # Build ordered node labels and colors
    labels = []
    node_colors = []
    label_map = {}
    idx = 0
    for month in months:
        for cst in cst_order:
            label = f"{month}_CST{cst}"
            labels.append(label)
            node_colors.append(cst_colors[cst])
            label_map[label] = idx
            idx += 1

    # Prepare transitions
    sources = []
    targets = []
    values = []
    transition_counts = {}

    for i in range(n_months - 1):
        month_a = months[i]
        month_b = months[i + 1]
        for _, row in pregnancy_df.iterrows():
            if pd.isna(row[month_a]) or pd.isna(row[month_b]):
                pass
            else:
                cst_a = int(row[month_a])
                cst_b = int(row[month_b])

                # Only process if CSTs are in the defined order
                if cst_a in cst_order and cst_b in cst_order:
                    label_a = f"{month_a}_CST{cst_a}"
                    label_b = f"{month_b}_CST{cst_b}"
                    key = (label_a, label_b)
                    transition_counts[key] = transition_counts.get(key, 0) + 1

    # Convert transitions to Sankey format
    for (label_a, label_b), count in transition_counts.items():
        sources.append(label_map[label_a])
        targets.append(label_map[label_b])
        values.append(count)

    # Create Sankey diagram
    fig = go.Figure(
        data=[
            go.Sankey(
                node=dict(
                    pad=15,
                    thickness=20,
                    line=dict(color="black", width=0.5),
                    label=labels,
                    color=node_colors,
                ),
                link=dict(
                    source=sources,
                    target=targets,
                    value=values,
                ),
            )
        ]
    )

    fig.update_layout(title_text=title, font_size=10)
    fig.write_html(output_file)
    print(f"Sankey diagram saved to {output_file}")

    if save_png:
        png_file = output_file.replace(".html", ".png")
        try:
            fig.write_image(png_file, width=1200, height=900)
            print(f"PNG version saved to {png_file}")
        except Exception as e:
            print(
                f"Could not save PNG (install kaleido with 'pip install kaleido'): {e}"
            )
