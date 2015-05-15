Click search icon in upper right-hand corner of desktop. Type "Terminal" and click on the application. 

In the terminal window, type 

```
cd /Temporary\ Files/
git clone https://github.com/shmohammadi86/RNASeq.git
sh
```

Setting up paths for tools

```
REPO="/Temporary Files/RNASeq"

for d in "$REPO"/tools/*; do 
   PATH="$PATH:$d"; 
done
export PATH
```