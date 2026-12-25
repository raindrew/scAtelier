"""scAtelier desktop launch entry point.

Called by: scatelier-studio (gui-scripts entry point)
"""


def main():
    """Entry point for 'scatelier-studio' console script."""
    from scatelier.gui.app import main as gui_main
    gui_main()


if __name__ == "__main__":
    main()
