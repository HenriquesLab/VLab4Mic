# **Contribution Guidelines**

Contributions are welcome and appreciated, however before submitting a pull request make sure to read this document and that the pull request follows all of the guidelines.  
We also reserve the right to not accept contributions that add no meaningful changes or go out of the scope of the project.

## **Contributions:**

### 🐛 **1. Report Bugs**

Report bugs at <https://github.com/HenriquesLab/VLab4Mic/issues>.

If you are reporting a bug, please include:

- Your operating system name and version.
- Any details about your local setup that might be helpful in troubleshooting.
- Detailed steps to reproduce the bug.

### 🐞 **2. Fix Bugs**

Look through the GitHub issues for bugs. Anything tagged with "bug"
and "help wanted" is open to whoever wants to implement it.

### 🗣️ **3. Submit Feedback**

The best way to send feedback is to file an issue at <https://github.com/HenriquesLab/VLab4Mic/issues>.

If you are proposing a feature:

- Explain in detail how it would work.
- Keep the scope as narrow as possible, to make it easier to implement.

## **Get Started!**

Ready to contribute? Here's how to set up **VLab4Mic** for local development.

1. Fork the **VLab4Mic** repo on GitHub.
2. Clone your fork locally:

   `$ git clone git@github.com:your_name_here/VLab4Mic.git`

3. Create a virtual environment (see the readme) and install VLab4Mic in editable mode, with the development and test dependencies:

   `$ pip install -e ".[all]"`

4. Create a branch for local development:

   `$ git checkout -b name-of-your-bugfix-or-feature`

   Now you can make your changes locally.

5. When you're done making changes, check that your changes pass our tests:

   `$ pytest`

   The test dependencies are installed by the `[all]` extra above.

6. Commit your changes and push your branch to GitHub:

   `$ git add .`  
   `$ git commit -m "Your detailed description of your changes."`  
   `$ git push origin name-of-your-bugfix-or-feature`

7. Submit a pull request through the GitHub website.

## **Pull Request Guidelines**

Before you submit a pull request, check that it meets these guidelines:

- The pull request should pass every existing test.
- The pull request should work for Python 3.10, 3.11, 3.12 and 3.13
- If the pull request adds functionality, new automated tests should be included in the pull request covering the new functionality
- Please ensure pytest coverage at least stays the same before you submit a pull request.
- The core development team reserves the right to reject pull requests, particularly if these only entail cosmetic changes to the code such as orthographic correction or the addition of type hints to variables.

## **Authorship Expectations**

The default way to recognise contributions is via the [contributors](https://github.com/HenriquesLab/VLab4Mic/graphs/contributors) section of the repository. The attribution of authorship to future publications derived from the VLab4Mic project are not given "automatically" to contributors and follow these guidelines:

- Authorship roles and expectations are discussed early on in the project and ultimately decided by the senior project lead (Ricardo Henriques). This is often an ongoing conversation throughout the project, as roles and contributions may change over time.
- All authors are expected to contribute significantly to the project. This includes conception, design, development of functionality, data acquisition, analysis and interpretation, and drafting and revising the manuscripts. These contributions are done with prior discussion and agreement of the senior project lead and core development team.

## **Code of Conduct**

Please note that this project follows a [Contributor Code of Conduct](https://www.contributor-covenant.org/version/3/0/code_of_conduct/). By participating in this project you agree to abide by its terms.

## **Communication**

If you have questions, feel free to ask via GitHub issues. For general inquiries, please contact the senior project lead, Ricardo Henriques.

Thank you for contributing to **VLab4Mic**! We appreciate your time and effort in making this project better.