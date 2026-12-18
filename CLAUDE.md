## ICEberg-scraper

This repository will hold a small tool to scrape entries from the ICEberg integrative conjugative elements database: https://tool2-mml.sjtu.edu.cn/ICEberg3/Browse.html

## The problem

The main table includes over 2000 ICEs. Only upon clicking the ICE name, you get to a screen which includes the 'basic information' of the ICE, such as organism name, ICE size, GC content, etc. Also, the coordinates in the host organism genome (this one is this most important one for me).

## The instructions

Write a (python?) program that scrapes this table. The program should:

- List the main table information of each ICE
- List the basic information of each ICE on the same row
- Have a flag to search for ICE or IME
- Have a flag to search for only experimentally validated (or not)
- Have a flag for how many ICEs to extract (a number, or all by default). For testing purposes just use 2?

## Guardrails

- Use python. I already installed Playwright + BeautifulSoup in the current conda environment, ASK ME before installing anything else that you might need.
- Make a clear plan, break down into individual milestones of managable size.
- I approve each milestone before continuing to the next one
